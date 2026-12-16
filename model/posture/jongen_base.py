"""Frozen Jongen 2016 parameter order and state initialization for the posture solver."""
import math

import numpy as np

ETA1B, ETA1C = math.log(0.5), math.log(0.001 / 1.001)          # B(3) exact; tables print -0.69 / -6.91

PARAMS = [  # (name, value, source)
    ('F_TREF', 60 / 135, 'A-T1a'), ('F_VART0', 35.2, 'A-T1a'), ('F_VVEN0', 153.4, 'A-T1a'), ('F_VTIS0', 15.9, 'A-T1a'),
    ('F_VCER0', 2.6, 'A-T1a'), ('F_VVIL0', 35.9, 'A-T1a'), ('F_CART', 0.33, 'A-T1a'), ('F_CVEN', 21.91, 'A-T1a'),
    ('F_CTIS', 0.35, 'A-T1a'), ('F_CCER', 0.06, 'A-T1a'), ('F_CVIL', 2.40, 'A-T1a'), ('F_RTISA', 2.81, 'A-T1a'),
    ('F_RTISV', 0.15, 'A-T1a'), ('F_RCERA', 7.24, 'A-T1a'), ('F_RCERV', 0.38, 'A-T1a'), ('F_RUMA', 3.84, 'A-T1a'),
    ('F_RUMV', 2.56, 'A-T1a'), ('F_EMAX', 7.71, 'A-T1a'), ('F_EMIN', 0.26, 'A-T1a'), ('F_V0MAX', 0.0, 'A-T1a'),
    ('F_V0MIN', 5.8, 'A-T1a'),
    ('M_T', 60 / 80, 'A-T1b'), ('M_VART0', 721, 'A-T1b'), ('M_VVEN0', 3604, 'A-T1b'), ('M_VTIS0', 504, 'A-T1b'),
    ('M_CART', 3.9, 'A-T1b'), ('M_CVEN', 308.9, 'A-T1b'), ('M_CTIS', 6.4, 'A-T1b'), ('M_RTISA', 0.67, 'A-T1b'),
    ('M_RTISV', 0.04, 'A-T1b'), ('M_RUTA', 5.71, 'A-T1b'), ('M_RUTV', 1.43, 'A-T1b'), ('M_R0UTV', 0.358, 'A-T1b'),
    ('M_P0UTV', -2.5, 'A-T1b'), ('M_P1UTV', 25.0, 'A-T1b'), ('M_EMAX', 1.83, 'A-T1b'), ('M_EMIN', 0.06, 'A-T1b'),
    ('M_V0MAX', 0.0, 'A-T1b'), ('M_V0MIN', 44.0, 'A-T1b'),
    ('IVS_VMAX', 350.0, 'DERIVED: 2 x 175 ml (B p.2475)'), ('IVS_P0', 5.0, 'DERIVED: steady-state IVS transmural'),
    ('IVS_P1', 350.0 / (math.pi * 2.4), 'DERIVED: Vmax/(pi*Civs,max)'),
    ('U_R0UMV', 2.05, 'B-T1'), ('U_P0UMV', -17.0, 'B-T1'), ('U_P1UMV', 10.0, 'B-T1'),
    ('U_R0UMA', 2.34, 'B-T1'), ('U_P0UMA', -27.0, 'B-T1'), ('U_P1UMA', 16.0, 'B-T1'),
    ('O_DPLAC', 0.0904, 'B s2.2.2 rule (steady-state fetal arterial pO2 18.5 mmHg); table A-T2 prints 0.082, which gives 18.25 here'), ('O_DLUNG', 0.169, 'A-T2'), ('O_QTISF', 0.336, 'A-T2'), ('O_QCERF', 0.131, 'A-T2'),
    ('O_QTISM', 10.0, 'A-T2'), ('O_THCER', 5.0, 'A-T2'), ('O_THTIS', 10.0, 'A-T2'),
    ('O_THTISM', 1e-6, 'NOT STATED: maternal threshold irrelevant (B p.2475); constant uptake'),
    ('O_PAIR', 160.0, 'A-T2'), ('O_ALPHA', 1.34, 'A-T2'), ('O_BETA', 3.1e-5, 'A-T2'), ('O_HBF', 0.17, 'A-T2'),
    ('O_HBM', 0.12, 'A-T2'), ('O_C1F', 1.04e4, 'A-T2'), ('O_C1M', 2.34e4, 'A-T2'), ('O_C2F', 150.0, 'A-T2'),
    ('O_C2M', 150.0, 'A-T2'),
    ('G_CREF', 0.107, 'A-T3'), ('G_GAMMA', 0.5, 'A-T3'), ('G_TAURC', 10.0, 'A-T3'),
    ('G_ETA1B', ETA1B, 'B(3) exact (table -0.69)'), ('G_ETA2B', -0.06, 'A-T3'), ('G_RBMIN', -1.0, 'A-T3'),
    ('G_RBMAX', 1.0, 'A-T3'), ('G_TAURB', 8.0, 'A-T3 (0 = no low-pass, thesis Ch.4)'), ('G_YREFB', 45.0, 'A-T3'),
    ('G_ETA1C', ETA1C, 'B(3) exact (table -6.91)'), ('G_ETA2C', 0.52, 'A-T3'), ('G_RCMIN', -0.001, 'A-T3'),
    ('G_RCMAX', 1.0, 'A-T3'), ('G_TAURCH', 2.0, 'A-T3'), ('G_YREFC', 18.1, 'A-T3'),
    ('G_WBS', 0.25, 'A-T3'), ('G_WCS', 0.75, 'A-T3'), ('G_WBV', 0.25, 'A-T3'), ('G_WCV', 0.75, 'A-T3'),
    ('G_DTV', 0.2, 'A-T3'), ('G_TAUTV', 1.5, 'A-T3'), ('G_KTV', 2.4, 'A-T3'),
    ('G_DTS', 2.0, 'A-T3'), ('G_TAUTS', 2.0, 'A-T3'), ('G_KTS', 1.2, 'A-T3'),
    ('G_DE', 2.0, 'A-T3'), ('G_TAUE', 8.0, 'A-T3'), ('G_KE', 1.2, 'A-T3'),
    ('G_DR', 2.0, 'A-T3'), ('G_TAUR', 6.0, 'A-T3'), ('G_KR', 4.2, 'A-T3'),
    ('G_DV', 5.0, 'A-T3'), ('G_TAUV', 20.0, 'A-T3'), ('G_KV', -1.2, 'A-T3'),
    ('S_PREST', 15.0, 'A s2.4'), ('S_WUM', 0.0, 'B(2): 0 = Part A, 1 = Part B'),
    ('S_GAIN', 1.0, 'ARPH: common multiplier of all effector gains k (1 = published)'),
    ('S_MRT', 0.0, 'Th 4.2 noise on R_tisa'), ('S_MRB', 0.0, 'Th 4.2 noise on r_b'), ('S_MEV', 0.0, 'Th 4.2 noise on e_v'),
]
NAMES = [p[0] for p in PARAMS]
IDX = {n: i for i, n in enumerate(NAMES)}
STATE = ['VM_ART', 'VM_VEN', 'VM_TIS', 'VM_IVS', 'MM_ART', 'MM_VEN', 'MM_TIS', 'MM_IVS', 'MM_H',
         'VF_ART', 'VF_VEN', 'VF_TIS', 'VF_CER', 'VF_VIL', 'MF_ART', 'MF_VEN', 'MF_TIS', 'MF_CER', 'MF_VIL', 'MF_H',
         'HM_PREV', 'HF_PREV', 'RCERA', 'RB', 'RC', 'XTV', 'XTS', 'XE', 'XR', 'XV'] + [f'PG{i}' for i in range(11)]
SI = {n: i for i, n in enumerate(STATE)}


def cO2(p, fetal=True):
    ahb = 1.34 * (0.17 if fetal else 0.12); c1 = 1.04e4 if fetal else 2.34e4; g = p ** 3 + 150 * p
    return ahb * g / (g + c1) + 3.1e-5 * p


def initial_state(P):
    """DERIVED steady-state guess (model_spec 6.6); exact steady state from steady_state()."""
    g = lambda n: P[IDX[n]]
    S = np.zeros(len(STATE))
    pa_m, pv_m, pt_m = 80.0, 5.0, 9.25
    S[SI['VM_ART']] = g('M_VART0') + g('M_CART') * pa_m; S[SI['VM_VEN']] = g('M_VVEN0') + g('M_CVEN') * pv_m
    S[SI['VM_TIS']] = g('M_VTIS0') + g('M_CTIS') * pt_m; S[SI['VM_IVS']] = 175.0
    pa, pv, pt, pc, pl = 45.0, 3.0, 5.13, 5.09, 19.8
    S[SI['VF_ART']] = g('F_VART0') + g('F_CART') * pa; S[SI['VF_VEN']] = g('F_VVEN0') + g('F_CVEN') * pv
    S[SI['VF_TIS']] = g('F_VTIS0') + g('F_CTIS') * pt; S[SI['VF_CER']] = g('F_VCER0') + g('F_CCER') * pc
    S[SI['VF_VIL']] = g('F_VVIL0') + g('F_CVIL') * pl
    hm = 0.5 * (g('M_V0MIN') + pv_m / g('M_EMIN') + g('M_V0MAX') + pa_m / g('M_EMAX'))
    hf = 0.5 * (g('F_V0MIN') + pv / g('F_EMIN') + g('F_V0MAX') + pa / g('F_EMAX'))
    S[SI['HM_PREV']] = hm; S[SI['HF_PREV']] = hf
    po2 = {'M_ART': 98, 'M_VEN': 98, 'M_TIS': 40, 'M_IVS': 40, 'M_H': 98, 'F_ART': 18.5, 'F_VEN': 16, 'F_TIS': 15.4,
           'F_CER': 15.4, 'F_VIL': 22, 'F_H': 16}
    vol = {'M_ART': S[SI['VM_ART']], 'M_VEN': S[SI['VM_VEN']], 'M_TIS': S[SI['VM_TIS']], 'M_IVS': 175.0, 'M_H': hm,
           'F_ART': S[SI['VF_ART']], 'F_VEN': S[SI['VF_VEN']], 'F_TIS': S[SI['VF_TIS']], 'F_CER': S[SI['VF_CER']],
           'F_VIL': S[SI['VF_VIL']], 'F_H': hf}
    for i, (k, p) in enumerate(po2.items()):
        S[SI[('MM_' if k[0] == 'M' else 'MF_') + {'ART': 'ART', 'VEN': 'VEN', 'TIS': 'TIS', 'IVS': 'IVS', 'H': 'H', 'CER': 'CER', 'VIL': 'VIL'}[k[2:]]]] = cO2(p, k[0] == 'F') * vol[k]
        S[SI['PG0'] + i] = p
    S[SI['RCERA']] = g('F_RCERA')
    return S
