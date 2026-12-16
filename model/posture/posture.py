"""Python interface to posture.c, the ARPH maternal posture model (2026-12-15), derived from uteroplacental_lpm.
Venous layout after Carson 2019; left-lateral flow split from Humphries 2020. See README.md.

The fetal side, IVS, placental exchange and fetal regulation are the Jongen et al. 2016 model and reuse its parameter
table (jongen_base.py PARAMS, unchanged). The ARPH additions (X_*) are listed in XPARAMS with their
source or the word ASSUMPTION. Resistances of the uterine tree are DERIVED by build() from stated targets.

    from fetosim.model.posture import posture as L
    P = L.build(); S = L.steady_state(P)
    o, S_end, ok = L.run(P, S, 600, put=L.contractions(600, [60], p_con=70, T_con=60))

The placental-exchange additions (X_QO2PLAC, X_FVO2_*) are off by default.
"""
import ctypes
import hashlib
import subprocess
from pathlib import Path

import numpy as np

from . import jongen_base as J

HERE = Path(__file__).resolve().parent

XPARAMS = [  # (name, default, source); values with DERIVED are overwritten by build()
    ('X_HRM0', 80.0, 'A-T1b maternal HR 80 bpm (Jongen M_T = 60/80 s)'),
    ('X_BR_ON', 1.0, 'switch: maternal arterial baroreflex on HR and systemic resistance'),
    ('X_BR_GHR', 0.6, 'ASSUMPTION: 0.6 bpm/mmHg, about 6-8 ms/mmHg spontaneous BRS at 80 bpm'),
    ('X_BR_GR', 0.01, 'ASSUMPTION: systemic resistance +1% per mmHg below set point'),
    ('X_BR_TAU', 3.0, 'ASSUMPTION: MAP sensing time constant [s]'),
    ('X_BR_TAUR', 15.0, 'ASSUMPTION: vascular (sympathetic) effector time constant [s]'),
    ('X_MAPSET', 80.0, 'DERIVED: set to the resting MAP by steady_state() (chronic reset)'),
    ('X_HRMIN', 45.0, 'ASSUMPTION: maternal HR clamp [bpm]'), ('X_HRMAX', 170.0, 'ASSUMPTION: maternal HR clamp [bpm]'),
    ('X_FLOW_LOW', 0.0, 'DERIVED: tissue-flow share of the bed below the aortic bifurcation (legs, pelvis; uterus separate)'),
    ('X_FLOW_REN', 0.0, 'DERIVED: tissue-flow share of the bed draining at renal-vein level'),
    ('X_FVEN_LOW', 0.30, 'ASSUMPTION: share of venous volume/compliance below the renal veins (sensitivity 0.2-0.4)'),
    ('X_FVEN_REN', 0.10, 'ASSUMPTION: share at renal-vein level'),
    ('X_RIVC1', 0.0, 'DERIVED: IVC origin to renal veins'), ('X_RIVC2', 0.0, 'DERIVED: IVC above the renal veins'),
    ('X_ROV', 0.0, 'DERIVED: ovarian/lumbar bypass, below renal veins to renal-vein level, not compressed'),
    ('X_RAZ', 0.0, 'DERIVED: ascending lumbar + azygos path to the central veins, not compressed'),
    ('X_K1', 1.0, 'FITTED: supine multiplier of X_RIVC1'), ('X_K2', 1.0, 'FITTED: supine multiplier of X_RIVC2'),
    ('X_ABD_IVC', 1.0, 'ASSUMPTION: IVC resistance x(1 + pabd/40 mmHg) during abdominal straining'),
    ('X_CP_ON', 1.0, 'switch: cardiopulmonary (low-pressure) reflex'),
    ('X_CP_GR', 0.125, 'van de Sande 2026 Table A9 (after Heldt): 0.5 PRU/mmHg on beds of roughly 4 PRU; relative conversion is ours'),
    ('X_CP_PS', 5.0, 'van de Sande 2026 Table A9: shape parameter [mmHg]'),
    ('X_CVSET', 5.0, 'DERIVED: resting central venous pressure (reset to the lateral state)'),
    ('X_BR_GV', 31.9, 'van de Sande 2026 Table A9: sum of venous unstressed-volume gains, arterial reflex [ml/mmHg]'),
    ('X_CP_GV', 123.7, 'van de Sande 2026 Table A9: same, cardiopulmonary reflex [ml/mmHg]'),
    ('X_TAUVU', 30.0, 'ASSUMPTION: venous tone time constant [s]'),
    ('X_GVF_L', 0.24, 'van de Sande 2026 Table A9: lower-body share of the venous gain'),
    ('X_GVF_R', 0.02, 'van de Sande 2026 Table A9: renal share'),
    ('X_RLEG_SUP', 1.0, 'EXPLORATORY: supine multiplier of the leg/pelvis arterial resistance (1 = off)'),
    ('X_RUT_SUP', 1.0, 'EXPLORATORY: supine multiplier of the uterine + arcuate + radial resistance (1 = off)'),
    ('X_RSYS', 1.0, 'scenario: chronic systemic arterial resistance multiplier'),
    ('X_TISSCALE', 1.0, 'DERIVED: maternal tissue R scale so that CO and MAP keep the Jongen values with the myometrial branch on'),
    ('X_MYO_ON', 1.0, 'switch: myometrial / AV-anastomotic branch (0 = Jongen topology)'),
    ('X_RUA', 0.0, 'DERIVED: uterine + arcuate arteries = 9% of upstream resistance (Clark 2018 network)'),
    ('X_RRAD', 0.0, 'DERIVED: radial arteries = 91% of upstream resistance (Clark 2018 network)'),
    ('X_RSP', 0.0, 'DERIVED: spiral arteries, node -> IVS'),
    ('X_RMA', 0.0, 'DERIVED: myometrial arterioles / AV anastomoses'),
    ('X_RMV', 0.0, 'DERIVED: myometrial venules (collapsible, A(6) law with the uterine-vein p0/p1)'),
    ('X_CRAD', 0.3, 'ASSUMPTION: radial-node compliance [ml/mmHg]'), ('X_VRAD0', 10.0, 'ASSUMPTION [ml]'),
    ('X_CMYO', 0.3, 'ASSUMPTION: myometrial blood compliance at rest [ml/mmHg] (arctan P-V as IVS, transmural 5 mmHg at rest)'),
    ('X_VMYO0', 30.0, 'ASSUMPTION: myometrial blood volume at rest [ml] (= V_max / 2)'),
    ('X_KRAD', 0.0, 'scenario: share of excess uterine pressure acting on radial arteries (0 keeps the Jongen calibration)'),
    ('X_KMYO', 1.0, 'ASSUMPTION: share of excess uterine pressure acting on the myometrial bed'),
    ('X_PTM0', 0.0, 'DERIVED: resting transmural pressure of compressible arteries'),
    ('X_P1C', 15.0, 'ASSUMPTION: collapse width of compressible arteries [mmHg]'),
    ('X_QO2MYO', 0.055, 'ASSUMPTION: myometrial VO2 3.3 ml/min (~0.3 ml/100 g/min x 1.1 kg), taken out of maternal tissue VO2'),
    ('X_MYOWORK', 0.5, 'ASSUMPTION: myometrial VO2 +50% per 70 mmHg excess uterine pressure'),
    ('X_CAD_TAU', 150.0, 'CHOSEN in experiments/maternal_posture_model_2026-12-15 (chemoreflex.py): the chemoreceptor reference '
                         'tracks fetal arterial pO2 with this time constant [s]. 0 = off (Jongen). One of 17 settings that keep '
                         'FHR within 5 bpm at 80% placental flow, give a transient 20-40 bpm fall recovering by 60 min at 40%, '
                         'and keep the cord-compression deceleration; not identified individually'),
    ('X_CAD_FRAC', 0.9, 'CHOSEN with X_CAD_TAU: fraction of the pO2 shift absorbed by adaptation'),
    ('X_CAD_Y0', 18.48, 'DERIVED: healthy resting fetal arterial pO2 of build() defaults (reference for resetting)'),
    # [P] placental oxygen exchange, experiments/placental_o2_2026-12-15. All 0 = off = Jongen exchange.
    ('X_QO2PLAC', 0.0, 'EXPLORATORY: uteroplacental (trophoblast) O2 consumption drawn from the intervillous space '
                       '[ml O2/s]. Jongen has none; in sheep the uteroplacental tissue takes the larger share of '
                       'uterine O2 uptake (Meschia, via Wilkening & Meschia 1983 abstract). 0 = off (Jongen)'),
    ('X_KMPLAC', 10.0, 'ASSUMPTION: Michaelis constant of that consumption [mmHg]; only matters when X_QO2PLAC > 0'),
    ('X_FVO2_GAIN', 0.0, 'EXPLORATORY: fetal oxygen-conserving response. Peripheral (non-cerebral) fetal O2 '
                         'consumption is multiplied by 1 - gain*(1 - y/y0), y = slow average of fetal arterial pO2. '
                         'Motivated by the behavioural-state shift to quiescent 1F when the mother is supine '
                         '(Stone et al. 2017, same cohort as Couper 2021). 0 = off (Jongen). FITTED, see README'),
    ('X_FVO2_MAX', 0.20, 'ASSUMPTION: cap on that reduction (20%); Gu 1985 saw at most 30% and only below '
                         'a fetal venous pO2 of 14 mmHg'),
    ('X_FVO2_TAU', 0.0, 'EXPLORATORY: time constant of the conserving response [s]. 0 = off (Jongen)'),
    ('X_FVO2_Y0', 0.0, 'DERIVED by steady_state(): resting fetal arterial pO2, the reference of the response'),
]
PARAMS = J.PARAMS + XPARAMS
NAMES = [p[0] for p in PARAMS]
IDX = {n: i for i, n in enumerate(NAMES)}
STATE = ['VM_ART', 'VM_VEN', 'VM_CV', 'VM_TISL', 'VM_TISU', 'VM_IVS', 'VM_RAD', 'VM_MYO',
         'MM_ART', 'MM_VEN', 'MM_CV', 'MM_TISL', 'MM_TISU', 'MM_IVS', 'MM_RAD', 'MM_MYO', 'MM_H',
         'VF_ART', 'VF_VEN', 'VF_TIS', 'VF_CER', 'VF_VIL', 'MF_ART', 'MF_VEN', 'MF_TIS', 'MF_CER', 'MF_VIL', 'MF_H',
         'HM_PREV', 'HF_PREV', 'RCERA', 'RB', 'RC', 'XTV', 'XTS', 'XE', 'XR', 'XV', 'XB', 'MBR', 'YAD',
         'VM_VR', 'VM_TISR', 'MM_VR', 'MM_TISR', 'XCP', 'DVU', 'YVO2'] + [f'PG{i}' for i in range(17)]
SI = {n: i for i, n in enumerate(STATE)}
INPUTS = [('put', None), ('pum', 0.0), ('ruta', 1.0), ('noise', 0.0), ('post', 0.0), ('mhr', 0.0), ('rsys', 1.0),
          ('vpool', 0.0), ('pabd', 0.0)]
OUT = ['fhr', 'ptm_a', 'po2_a', 'q_ivs', 'q_utv', 'v_ivs', 'po2_tis', 'po2_cer', 'q_tisa', 'q_cera', 'q_uma', 'q_umv',
       'v_villi', 'r_b', 'r_c', 'p_ut', 'e_s', 'e_v', 'z_tv', 'z_ts', 'q_co',
       'map_m', 'hr_m', 'qco_m', 'sv_m', 'p_cv', 'p_vl', 'q_ivc', 'q_ut', 'p_rad', 'q_ma', 'q_mv', 'p_myo', 'po2_myo',
       'po2_ma', 'po2_ivs', 'p_ivs', 'r_ut', 'po2_uv', 'm_br', 'vo2_myo', 'p_im', 'po2_fv', 'p_dist',
       'q_orig', 'q_ov', 'q_az', 'p_vr', 'q_bif', 'dvu', 'q_ren', 'cp_err', 'v_tot',
       'vo2_f', 'vo2_plac', 'qd_plac']

DESIGN = dict(
    # left lateral flows / cardiac output 5.69 L/min, Humphries 2020 Table 3 (n=10)
    f_bif=1.57/5.69, f_orig=0.97/5.69, f_az=0.31/5.69, f_ivcren=2.89/5.69,
    g_vl=1.5,        # FITTED: left lateral pressure drop, veins below the renal veins to central [mmHg]
    h_ren=0.5,       # ASSUMPTION: share of that drop above the renal veins
  # targets used by build(); values and sources
    map=80.0,        # A: maternal transmural arterial pressure 80 mmHg
    pv=5.0,          # A: maternal venous 5 mmHg (here: central venous filling pressure)
    p_ivs=20.0,      # DERIVED (spec 6.6): IVS absolute pressure 20 mmHg at rest
    q_ivs=10.5,      # A: 630 ml/min to the IVS (9% of CO)
    f_ivs=0.8,       # A: 70-90% of uterine flow reaches the IVS; midpoint. Clark 2018 network gives 0.51
    up_frac=0.52,    # Clark 2018 network: upstream (uterine+arcuate+radial) share of total uterine resistance
    rad_frac=0.91,   # Clark 2018 network: radial share of upstream resistance
    p_myo=20.0,      # ASSUMPTION: myometrial capillary absolute pressure equals IVS pressure at rest
)

_lib = None


def lib():
    global _lib
    if _lib is None:
        src = HERE / 'posture.c'; tag = hashlib.sha256(src.read_bytes()).hexdigest()[:12]
        so = HERE / f'build/posture_{tag}.so'
        if not so.exists():
            so.parent.mkdir(exist_ok=True)
            subprocess.run(['cc', '-O3', '-shared', '-fPIC', '-o', str(so), str(src), '-lm'], check=True)
        L = ctypes.CDLL(str(so)); d = ctypes.POINTER(ctypes.c_double)
        L.simulate.argtypes = [d, d, ctypes.c_int, ctypes.c_double, d, ctypes.c_int, ctypes.c_double, ctypes.c_int, d]
        L.simulate.restype = ctypes.c_int
        assert L.n_par() == len(NAMES) and L.n_state() == len(STATE) and L.n_out() == len(OUT) and L.n_in() == len(INPUTS)
        _lib = L
    return _lib


def build(myo=True, baro=True, design=None, jongen_chemo=False, **kw):
    """Parameter vector with DERIVED uterine-tree resistances. kw overrides any parameter after derivation,
    except the R_* multipliers rrad_mult / rsp_mult / rma_mult, which scale the derived values (scenarios)."""
    d = dict(DESIGN, **(design or {}))
    mult = {k: kw.pop(k, 1.0) for k in ('rrad_mult', 'rsp_mult', 'rma_mult', 'rua_mult')}
    P = np.array([p[1] for p in PARAMS], float)
    g = lambda n: P[IDX[n]]
    P[IDX['O_DPLAC']] = 0.0904                       # as models/jongen_ctg (B s2.2.2 rule)
    q_ivs = d['q_ivs']; q_myo = q_ivs * (1 / d['f_ivs'] - 1) if myo else 0.0; q_ut = q_ivs + q_myo
    q_tis = (d['map'] - d['pv']) / (g('M_RTISA') + g('M_RTISV'))
    q_co = q_tis - q_myo + q_ut; q_t = q_tis - q_myo                # cardiac output, non-uterine tissue flow
    q_bif, q_o, q_a, q_r = (d[k] * q_co for k in ('f_bif', 'f_orig', 'f_az', 'f_ivcren'))
    q_by = q_bif - q_o - q_a                                        # mass balance: ovarian/lumbar bypass
    P[IDX['X_FLOW_LOW']] = (q_bif - q_ut) / q_t; P[IDX['X_FLOW_REN']] = (q_r - q_o - q_by) / q_t
    G, h = d['g_vl'], d['h_ren']
    P[IDX['X_RAZ']] = G / q_a; P[IDX['X_RIVC1']] = (1 - h) * G / q_o
    P[IDX['X_ROV']] = (1 - h) * G / q_by; P[IDX['X_RIVC2']] = h * G / q_r
    pv_l = d['pv'] + G
    p_rad = d['map'] - d['up_frac'] * (d['map'] - pv_l)
    r_up = (d['map'] - p_rad) / q_ut
    P[IDX['X_RUA']] = (1 - d['rad_frac']) * r_up * mult['rua_mult']
    P[IDX['X_RRAD']] = d['rad_frac'] * r_up * mult['rrad_mult']
    P[IDX['X_RSP']] = (p_rad - d['p_ivs']) / q_ivs * mult['rsp_mult']
    P[IDX['X_PTM0']] = 0.5 * (p_rad + d['p_ivs']) - g('S_PREST')
    P[IDX['X_MYO_ON']] = 1.0 if myo else 0.0
    if myo:
        P[IDX['X_RMA']] = (p_rad - d['p_myo']) / q_myo * mult['rma_mult']
        P[IDX['X_RMV']] = (d['p_myo'] - pv_l) / q_myo
        P[IDX['X_TISSCALE']] = q_tis / (q_tis - q_myo)
    else:
        P[IDX['X_RMA']] = P[IDX['X_RMV']] = 1.0
    P[IDX['X_BR_ON']] = 1.0 if baro else 0.0
    if jongen_chemo:
        P[IDX['X_CAD_TAU']] = 0.0                                  # published Jongen chemoreflex, no adaptation
    for k, v in kw.items():
        P[IDX[k]] = v
    return P


def _ptr(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def cO2(p, fetal=True):
    return J.cO2(p, fetal)


def sO2(p, fetal=True):
    """Hb saturation from the model's dissociation curve (A(14) without the dissolved term)."""
    c1 = 1.04e4 if fetal else 2.34e4; g = np.asarray(p) ** 3 + 150 * np.asarray(p)
    return g / (g + c1)


def initial_state(P):
    """Guess near the design steady state; steady_state() then integrates to equilibrium."""
    g = lambda n: P[IDX[n]]
    SJ = J.initial_state(P[:len(J.NAMES)])
    jg = lambda n: SJ[J.SI[n]]
    S = np.zeros(len(STATE))
    fl, fvl, fn, fvn = g('X_FLOW_LOW'), g('X_FVEN_LOW'), g('X_FLOW_REN'), g('X_FVEN_REN')
    pa_m, pt = 80.0, 9.25
    # resting drops from the DERIVED resistances and the Humphries 2020 lateral flows (CO about 113.5 ml/s)
    dp1 = g('X_RAZ') * DESIGN['f_az'] * 113.5
    q_o = DESIGN['f_orig'] * 113.5; dp1, dp2 = q_o * g('X_RIVC1'), dp1 - q_o * g('X_RIVC1')
    S[SI['VM_ART']] = g('M_VART0') + g('M_CART') * pa_m
    S[SI['VM_VEN']] = fvl * (g('M_VVEN0') + g('M_CVEN') * (5.0 + dp2 + dp1))
    S[SI['VM_CV']] = (1 - fvl - fvn) * (g('M_VVEN0') + g('M_CVEN') * 5.0)
    S[SI['VM_TISL']] = fl * (g('M_VTIS0') + g('M_CTIS') * pt)
    S[SI['VM_TISU']] = (1 - fl - fn) * (g('M_VTIS0') + g('M_CTIS') * pt)
    S[SI['VM_VR']] = fvn * (g('M_VVEN0') + g('M_CVEN') * (5.0 + dp2)); S[SI['VM_TISR']] = fn * (g('M_VTIS0') + g('M_CTIS') * pt)
    S[SI['XCP']] = g('X_CVSET')
    S[SI['VM_IVS']] = 175.0
    p_rad = 2 * (g('X_PTM0') + g('S_PREST')) - DESIGN['p_ivs']          # inverts the X_PTM0 definition in build()
    S[SI['VM_RAD']] = g('X_VRAD0') + g('X_CRAD') * (p_rad - g('S_PREST'))
    S[SI['VM_MYO']] = g('X_VMYO0')
    po2m = dict(ART=98, VEN=45, CV=98, TISL=40, TISU=40, IVS=40, RAD=98, MYO=60, VR=45, TISR=40)
    for k, p in po2m.items():
        S[SI['MM_' + k]] = cO2(p, False) * S[SI['VM_' + k]]
    hm = jg('HM_PREV'); S[SI['HM_PREV']] = hm; S[SI['MM_H']] = cO2(98, False) * hm
    for k in ['VF_ART', 'VF_VEN', 'VF_TIS', 'VF_CER', 'VF_VIL', 'MF_ART', 'MF_VEN', 'MF_TIS', 'MF_CER', 'MF_VIL', 'MF_H',
              'HF_PREV', 'RCERA', 'RB', 'RC', 'XTV', 'XTS', 'XE', 'XR', 'XV']:
        S[SI[k]] = jg(k)
    S[SI['XB']] = g('X_MAPSET'); S[SI['MBR']] = 1.0; S[SI['YAD']] = g('X_CAD_Y0')
    S[SI['YVO2']] = g('X_FVO2_Y0') if g('X_FVO2_Y0') > 0 else g('X_CAD_Y0')
    pgs = [98, 45, 98, 40, 40, 40, 98, 98, 60, 18.5, 16, 15.4, 15.4, 22, 16, 45, 40]
    S[SI['PG0']:SI['PG0'] + 17] = pgs
    return S


def inputs_matrix(n, P, **inp):
    M = np.empty((len(INPUTS), n))
    for j, (k, dflt) in enumerate(INPUTS):
        v = inp.pop(k, None)
        if v is None:
            v = P[IDX['S_PREST']] if k == 'put' else dflt
        v = np.asarray(v, float)
        M[j] = v if v.ndim else np.full(n, float(v))
        assert M[j].shape == (n,), f'input {k}: length {M[j].shape} != {n}'
    assert not inp, f'unknown inputs {list(inp)}'
    return np.ascontiguousarray(M)


def run(P, S, t_total, dt=0.02, du=0.5, out_every=None, copy_state=True, **inp):
    """Integrate t_total seconds from state S. Input arrays (see INPUTS) are sampled every du seconds and must have
    int(round(t_total/du)) + 1 samples; scalars are broadcast. Returns (outputs dict, final state, ok)."""
    n_in = int(round(t_total / du)) + 1
    M = inputs_matrix(n_in, P, **inp)
    n_steps = int(round(t_total / dt)) + 1
    out_every = out_every or max(1, int(round(0.5 / dt)))
    nrec = (n_steps + out_every - 1) // out_every
    out = np.zeros(nrec * len(OUT)); S = np.array(S, float) if copy_state else S
    P = np.ascontiguousarray(P, float)
    bad = lib().simulate(_ptr(P), _ptr(S), n_steps, dt, _ptr(M), n_in, du, out_every, _ptr(out))
    o = out.reshape(nrec, len(OUT))
    res = {k: o[:, i] for i, k in enumerate(OUT)}; res['t'] = np.arange(nrec) * out_every * dt
    return res, S, bad == 0


def steady_state(P, dt=0.02, t_max=20000.0, tol=1e-4):
    """Rest until fetal p_tm,a, fetal pO2,a, maternal MAP and myometrial pO2 change < tol per s (as Jongen A s2.4).
    With the baroreflex on, X_MAPSET is first set to the resting MAP (chronic reset), so the reflex is silent at rest.
    With chemoreflex resetting on, the chronic state is the fixed point where YAD equals the resting fetal pO2,a:
    YAD is held fixed within each 100 s chunk (tau -> infinity) and set to the chunk's mean pO2,a after it.
    Raises RuntimeError if no steady state is reached (e.g. a reflex limit cycle). Modifies P[X_MAPSET] in place."""
    br, tau, ftau = P[IDX['X_BR_ON']], P[IDX['X_CAD_TAU']], P[IDX['X_FVO2_TAU']]
    Pt = P.copy(); Pt[IDX['X_BR_ON']] = 0.0; Pt[IDX['X_CAD_TAU']] = 1e12 if tau > 0 else 0.0
    Pt[IDX['X_FVO2_TAU']] = 0.0          # silent at rest by construction; reference is set after convergence
    S = initial_state(P); t, rate = 0.0, np.inf
    while t < t_max:
        o, S, ok = run(Pt, S, 100, dt=dt, out_every=int(round(1 / dt)))
        assert ok, 'steady-state run became non-finite'
        t += 100
        rate = max(abs(o[k][-1] - o[k][-11]) / 10 for k in ('ptm_a', 'po2_a', 'map_m', 'po2_myo', 'p_vl'))
        if tau > 0:
            gap = abs(S[SI['YAD']] - o['po2_a'][-1]); S[SI['YAD']] = o['po2_a'][-50:].mean()
            rate = max(rate, gap / 100)
        if rate < tol:
            break
    else:
        raise RuntimeError(f'no steady state within {t_max} s (rate {rate:.2e}; FHR range over last 100 s '
                           f'{o["fhr"].min():.1f}-{o["fhr"].max():.1f})')
    P[IDX['X_MAPSET']] = o['map_m'][-1]; S[SI['XB']] = o['map_m'][-1]; S[SI['MBR']] = 1.0
    if tau > 0:                      # adaptation is silent at rest: reference equals the resting fetal arterial pO2
        P[IDX['X_CAD_Y0']] = S[SI['YAD']] = o['po2_a'][-1]
    P[IDX['X_CVSET']] = S[SI['XCP']] = o['p_cv'][-1]; S[SI['DVU']] = 0.0
    P[IDX['X_BR_ON']] = br; P[IDX['X_CAD_TAU']] = tau; P[IDX['X_FVO2_TAU']] = ftau
    if ftau > 0:                     # the conserving response is silent at rest: reference = resting fetal pO2
        P[IDX['X_FVO2_Y0']] = S[SI['YVO2']] = o['po2_a'][-1]
    return S


def contractions(t_total, onsets, p_con=70.0, T_con=60.0, p_rest=15.0, du=0.5):
    """Uterine pressure [mmHg] with sin^2 contractions (A(8)) starting at each onset [s], sampled every du s.
    p_con and T_con may be scalars or one value per onset."""
    t = np.arange(int(round(t_total / du)) + 1) * du
    p = np.full(len(t), p_rest)
    pc = np.broadcast_to(np.asarray(p_con, float), (len(onsets),)); Tc = np.broadcast_to(np.asarray(T_con, float), (len(onsets),))
    for t0, a, T in zip(onsets, pc, Tc):
        m = (t > t0) & (t < t0 + T)
        p[m] += a * np.sin(np.pi * (t[m] - t0) / T) ** 2
    return p


def ramp(t_total, t_on, t_rise, level, base=0.0, t_off=None, du=0.5):
    """Piecewise-linear step: base until t_on, linear to level over t_rise, back to base from t_off over t_rise."""
    t = np.arange(int(round(t_total / du)) + 1) * du
    x = [0, t_on, t_on + t_rise] + ([t_off, t_off + t_rise] if t_off is not None else []) + [t_total + 1]
    y = [0, 0, 1] + ([1, 0] if t_off is not None else []) + ([0] if t_off is not None else [1])
    return base + (level - base) * np.interp(t, x, y)
