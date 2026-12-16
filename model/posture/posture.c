/* ARPH maternal posture model (2026-12-15). Derived from models/uteroplacental_lpm/lpm.c; changes are marked [P]:
   three venous compartments (below the renal veins, renal-vein level, central), two compressible IVC segments, a lumbar/ovarian
   bypass and an azygos path (layout after Carson 2019), a renal tissue bed, and arterial + cardiopulmonary reflexes on
   resistance and venous unstressed volume. The supine aortic resistance of lpm.c is removed. Original header follows.
   ARPH extended uteroplacental lumped-parameter model (2026-11-03).
   Fetal side, IVS, placental exchange and fetal regulation are the Jongen et al. 2016 (Part A/B) model,
   copied from models/jongen_ctg/jongen.c (equation tags A(n)/B(n) as there). ARPH additions, marked [X]:
     maternal baroreflex on HR and systemic resistance; time-varying maternal HR; lower/upper body tissue
     beds; IVC with posture-dependent compression and a collateral path; central venous compartment;
     uterine tree split after Clark et al. 2018 (uterine+arcuate -> radial -> node -> spiral->IVS || myometrial
     bed / AV anastomoses -> veins) with contraction compression of radial arteries (k_rad) and of the
     myometrial bed (k_myo); myometrial O2 consumption rising with contraction; abdominal pressure input.
   Forward Euler. Parameters P[] and state S[] use the index order of lpm.py (NAMES / STATE). */
#include <math.h>
#include <string.h>
#include <stdlib.h>

enum {  /* parameters, same order as lpm.py PARAMS (Jongen block first, unchanged order) */
  F_TREF, F_VART0, F_VVEN0, F_VTIS0, F_VCER0, F_VVIL0, F_CART, F_CVEN, F_CTIS, F_CCER, F_CVIL,
  F_RTISA, F_RTISV, F_RCERA, F_RCERV, F_RUMA, F_RUMV, F_EMAX, F_EMIN, F_V0MAX, F_V0MIN,
  M_T, M_VART0, M_VVEN0, M_VTIS0, M_CART, M_CVEN, M_CTIS, M_RTISA, M_RTISV, M_RUTA, M_RUTV, M_R0UTV, M_P0UTV, M_P1UTV,
  M_EMAX, M_EMIN, M_V0MAX, M_V0MIN, IVS_VMAX, IVS_P0, IVS_P1,
  U_R0UMV, U_P0UMV, U_P1UMV, U_R0UMA, U_P0UMA, U_P1UMA,
  O_DPLAC, O_DLUNG, O_QTISF, O_QCERF, O_QTISM, O_THCER, O_THTIS, O_THTISM, O_PAIR, O_ALPHA, O_BETA, O_HBF, O_HBM,
  O_C1F, O_C1M, O_C2F, O_C2M,
  G_CREF, G_GAMMA, G_TAURC, G_ETA1B, G_ETA2B, G_RBMIN, G_RBMAX, G_TAURB, G_YREFB,
  G_ETA1C, G_ETA2C, G_RCMIN, G_RCMAX, G_TAURCH, G_YREFC, G_WBS, G_WCS, G_WBV, G_WCV,
  G_DTV, G_TAUTV, G_KTV, G_DTS, G_TAUTS, G_KTS, G_DE, G_TAUE, G_KE, G_DR, G_TAUR, G_KR, G_DV, G_TAUV, G_KV,
  S_PREST, S_WUM, S_GAIN, S_MRT, S_MRB, S_MEV,
  /* [X] maternal regulation and posture */
  X_HRM0, X_BR_ON, X_BR_GHR, X_BR_GR, X_BR_TAU, X_BR_TAUR, X_MAPSET, X_HRMIN, X_HRMAX,
  X_FLOW_LOW, X_FLOW_REN, X_FVEN_LOW, X_FVEN_REN, X_RIVC1, X_RIVC2, X_ROV, X_RAZ, X_K1, X_K2, X_ABD_IVC,
  X_CP_ON, X_CP_GR, X_CP_PS, X_CVSET, X_BR_GV, X_CP_GV, X_TAUVU, X_GVF_L, X_GVF_R, X_RLEG_SUP, X_RUT_SUP, X_RSYS, X_TISSCALE,
  /* [X] uterine tree and myometrium */
  X_MYO_ON, X_RUA, X_RRAD, X_RSP, X_RMA, X_RMV, X_CRAD, X_VRAD0, X_CMYO, X_VMYO0,
  X_KRAD, X_KMYO, X_PTM0, X_P1C, X_QO2MYO, X_MYOWORK,
  /* [X] slow chemoreflex resetting (0 = off, Jongen) */
  X_CAD_TAU, X_CAD_FRAC, X_CAD_Y0,
  /* [P] placental oxygen exchange additions (all 0 = off, Jongen) */
  X_QO2PLAC, X_KMPLAC, X_FVO2_GAIN, X_FVO2_MAX, X_FVO2_TAU, X_FVO2_Y0,
  NPAR
};

enum {  /* state */
  VM_ART, VM_VEN, VM_CV, VM_TISL, VM_TISU, VM_IVS, VM_RAD, VM_MYO,
  MM_ART, MM_VEN, MM_CV, MM_TISL, MM_TISU, MM_IVS, MM_RAD, MM_MYO, MM_H,
  VF_ART, VF_VEN, VF_TIS, VF_CER, VF_VIL, MF_ART, MF_VEN, MF_TIS, MF_CER, MF_VIL, MF_H,
  HM_PREV, HF_PREV, RCERA, RB, RC, XTV, XTS, XE, XR, XV, XB, MBR, YAD,
  VM_VR, VM_TISR, MM_VR, MM_TISR, XCP, DVU, YVO2,   /* [P] */
  PG0, /* 15 pO2 warm starts + 2 [P] (vr, tisR): m art ven cv tisL tisU ivs h rad myo, f art ven tis cer vil h */
  NSTATE = PG0 + 17
};

enum { IN_PUT, IN_PUM, IN_RUTA, IN_NOISE, IN_POST, IN_MHR, IN_RSYS, IN_VPOOL, IN_PABD, NIN };
#define NOUT 56

static double pO2_of(double c, double ahb, double c1, double c2, double beta, double guess) {
  double p = guess > 0.5 ? guess : 20.0;
  for (int it = 0; it < 8; it++) {
    double g = p*p*p + c2*p, gp = 3*p*p + c2;
    double f = ahb*g/(g + c1) + beta*p - c;
    double d = ahb*c1*gp/((g + c1)*(g + c1)) + beta;
    double np = p - f/d;
    if (np < 0.01) np = 0.5*p;
    if (fabs(np - p) < 1e-10) { p = np; break; }
    p = np;
  }
  return p;
}

static double cO2_of(double p, double ahb, double c1, double c2, double beta) {
  double g = p*p*p + c2*p; return ahb*g/(g + c1) + beta*p;
}

static double fatan(double ptm, double p0, double p1) { return 0.5 + atan((ptm - p0)/p1)/M_PI; }

static double rvar(double ptm, double r0, double p0, double p1, double rref) {  /* A(6) */
  double f = fatan(ptm, p0, p1); double r = r0/(f*f); return r > rref ? r : rref;
}

/* [X] resistance of a vessel embedded in contracting myometrium: equals r_rest at zero excess pressure and
   follows the A(6) collapse law as the transmural pressure ptm0 is reduced by k*(p_ut - p_rest) */
static double rcomp(double r_rest, double k, double dp, double ptm0, double p1) {
  double f0 = fatan(ptm0, 0.0, p1), f = fatan(ptm0 - k*dp, 0.0, p1); return r_rest*(f0/f)*(f0/f);
}

static double gompertz(double y, double eta1, double eta2, double rmin, double rmax, double yref) {  /* A(21) */
  return rmin + (rmax - rmin)*exp(eta1*exp(eta2*(y - yref)));
}

static double clamp(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }

/* in: NIN rows of n_in samples each (row-major, sampled every du s, linear interpolation):
   put [mmHg], pum [mmHg], ruta [x arterial path to the IVS: uterine+arcuate+radial and spiral; as Jongen R_uta], noise [unit SD], post [0 lateral .. 1 supine], mhr [bpm added],
   rsys [x systemic arterial R], vpool [ml added to lower-body venous unstressed volume], pabd [mmHg]. */
static double interp(const double *a, int n, double t, double du) {
  double x = t/du; int i = (int)floor(x);
  if (i < 0) return a[0];
  if (i >= n - 1) return a[n - 1];
  double w = x - i; return a[i]*(1 - w) + a[i + 1]*w;
}

int simulate(const double *P, double *S, int n_steps, double dt, const double *in, int n_in, double du,
             int out_every, double *out) {
  const double ahbf = P[O_ALPHA]*P[O_HBF], ahbm = P[O_ALPHA]*P[O_HBM];
  int nTv = (int)lround(P[G_DTV]/dt), nTs = (int)lround(P[G_DTS]/dt), nE = (int)lround(P[G_DE]/dt);
  int nR = (int)lround(P[G_DR]/dt), nV = (int)lround(P[G_DV]/dt);
  int nb = 1 + (nV > nTs ? nV : nTs); if (nb < 1 + nTv) nb = 1 + nTv; if (nb < 1 + nE) nb = 1 + nE; if (nb < 1 + nR) nb = 1 + nR;
  double *bv = calloc(nb, sizeof(double)), *bs = calloc(nb, sizeof(double));
  int head = 0, rec = 0, bad = 0;
  double *pg = S + PG0;
  const double fl = P[X_FLOW_LOW], fn = P[X_FLOW_REN], fu = 1 - fl - fn, fvl = P[X_FVEN_LOW], fvn = P[X_FVEN_REN], fvu = 1 - fvl - fvn, myo = P[X_MYO_ON];
  const double cvl = fvl*P[M_CVEN], cvn = fvn*P[M_CVEN], v0vn = fvn*P[M_VVEN0], ccv = fvu*P[M_CVEN], v0vl = fvl*P[M_VVEN0], v0cv = fvu*P[M_VVEN0];
  const double ctl = fl*P[M_CTIS], ctu = fu*P[M_CTIS], ctn = fn*P[M_CTIS], v0tn = fn*P[M_VTIS0], v0tl = fl*P[M_VTIS0], v0tu = fu*P[M_VTIS0];
  const double qtis_m = P[O_QTISM] - myo*P[X_QO2MYO];
  for (int k = 0; k < n_steps; k++) {
    double t = k*dt, u[NIN];
    for (int j = 0; j < NIN; j++) u[j] = interp(in + (size_t)j*n_in, n_in, t, du);
    double p_ut = u[IN_PUT] + u[IN_PABD], dp = p_ut - P[S_PREST]; if (dp < 0) dp = 0;
    double p_um = P[S_WUM]*(p_ut - P[S_PREST]) + u[IN_PUM];                                     /* B(2) */
    double N = u[IN_NOISE];

    /* ---------- mother [X] ---------- */
    double pa_m = (S[VM_ART] - P[M_VART0])/P[M_CART];
    double pv_l = (S[VM_VEN] - v0vl - u[IN_VPOOL] + P[X_GVF_L]*S[DVU])/cvl;
    double p_vr = (S[VM_VR] - v0vn + P[X_GVF_R]*S[DVU])/cvn, pt_n = (S[VM_TISR] - v0tn)/ctn;
    double p_cv = (S[VM_CV] - v0cv + (1 - P[X_GVF_L] - P[X_GVF_R])*S[DVU])/ccv;
    double pt_l = (S[VM_TISL] - v0tl)/ctl, pt_u = (S[VM_TISU] - v0tu)/ctu;
    double br = P[X_BR_ON] > 0, err = P[X_MAPSET] - S[XB];
    double hr_m = clamp(P[X_HRM0] + u[IN_MHR] + br*P[X_BR_GHR]*err, P[X_HRMIN], P[X_HRMAX]);
    double m_br = br ? S[MBR] : 1.0;
    double cpe = P[X_CP_ON]*P[X_CP_PS]*atan((P[X_CVSET] - S[XCP])/P[X_CP_PS]);   /* [P] cardiopulmonary error */
    double post = clamp(u[IN_POST], 0, 1);
    double m_abd = 1 + P[X_ABD_IVC]*(u[IN_PABD] > 0 ? u[IN_PABD] : 0)/40.0;
    double r1 = P[X_RIVC1]*(1 + post*(P[X_K1] - 1))*m_abd, r2 = P[X_RIVC2]*(1 + post*(P[X_K2] - 1))*m_abd;   /* [P] */
    double rsys = P[X_RSYS]*u[IN_RSYS]*m_br*P[X_TISSCALE];
    double rtisa_n = P[M_RTISA]*rsys/fn, rtisv_n = P[M_RTISV]*P[X_TISSCALE]/fn;
    double rtisa_l = P[M_RTISA]*rsys/fl*(1 + post*(P[X_RLEG_SUP] - 1)), rtisa_u = P[M_RTISA]*rsys/fu;
    double rtisv_l = P[M_RTISV]*P[X_TISSCALE]/fl, rtisv_u = P[M_RTISV]*P[X_TISSCALE]/fu;
    double fr = S[VM_IVS]/P[IVS_VMAX]; if (fr < 1e-6) fr = 1e-6; if (fr > 1 - 1e-6) fr = 1 - 1e-6;
    double pivs = P[IVS_P0] + P[IVS_P1]*tan(M_PI*(fr - 0.5)) + p_ut;                         /* A(3) inverse, absolute */
    double ptm_utv = 0.5*(pivs + pv_l) - p_ut;                                                 /* A(7) */
    double rutv = rvar(ptm_utv, P[M_R0UTV], P[M_P0UTV], P[M_P1UTV], P[M_RUTV]);
    double p_im = P[S_PREST] + P[X_KMYO]*dp;                    /* intramyometrial pressure seen by the myometrial bed */
    double p_rad = P[S_PREST] + (S[VM_RAD] - P[X_VRAD0])/P[X_CRAD];   /* radial node: stiff, compression acts via R only */
    double r_up = (P[X_RUA] + rcomp(P[X_RRAD], P[X_KRAD], dp, P[X_PTM0], P[X_P1C]))*u[IN_RUTA]*(1 + post*(P[X_RUT_SUP] - 1));   /* [P] */
    double p_dist = pa_m;
    double q_up = (p_dist - p_rad)/r_up, q_sp = (p_rad - pivs)/(P[X_RSP]*u[IN_RUTA]);
    /* myometrial blood: bounded arctan P-V as the IVS A(3); X_VMYO0 = volume at rest (half of V_max), X_CMYO = compliance there */
    double vmx = 2*P[X_VMYO0], fm = clamp(S[VM_MYO]/vmx, 1e-6, 1 - 1e-6);
    double p_myo = p_im + 5.0 + vmx/(M_PI*P[X_CMYO])*tan(M_PI*(fm - 0.5));
    double q_ma = 0, q_mv = 0;
    if (myo > 0) {
      q_ma = (p_rad - p_myo)/rcomp(P[X_RMA], P[X_KMYO], dp, P[X_PTM0], P[X_P1C]);
      q_mv = (p_myo - pv_l)/rvar(0.5*(p_myo + pv_l) - p_im, 0.25*P[X_RMV], P[M_P0UTV], P[M_P1UTV], P[X_RMV]);
    }
    double ved_m = P[M_V0MIN] + p_cv/P[M_EMIN], vee_m = P[M_V0MAX] + pa_m/P[M_EMAX];
    double hm = 0.5*(ved_m + vee_m), qco_m = (ved_m - vee_m)*hr_m/60.0;
    double qv_m = (hm - S[HM_PREV])/dt, qin_m = qco_m + qv_m;
    double qtl_a = (p_dist - pt_l)/rtisa_l, qtl_v = (pt_l - pv_l)/rtisv_l;
    double qtu_a = (pa_m - pt_u)/rtisa_u, qtu_v = (pt_u - p_cv)/rtisv_u;
    double qutv = (pivs - pv_l)/rutv, q_1 = (pv_l - p_vr)/r1, q_ov = (pv_l - p_vr)/P[X_ROV], q_az = (pv_l - p_cv)/P[X_RAZ];
    double q_2 = (p_vr - p_cv)/r2, q_lr = q_1 + q_ov, qtn_a = (pa_m - pt_n)/rtisa_n, qtn_v = (pt_n - p_vr)/rtisv_n;

    /* ---------- fetus (unchanged Jongen) ---------- */
    double xTv = S[XTV], xTs = S[XTS], xE = S[XE], xR = S[XR], xV = S[XV], g = P[S_GAIN];
    double zTv = g*P[G_KTV]*xTv, zTs = g*P[G_KTS]*xTs, zE = g*P[G_KE]*xE, zR = g*P[G_KR]*xR, zV = g*P[G_KV]*xV;
    double T = P[F_TREF]*(1 + zTv - zTs);                                                       /* A(25) */
    double emax = P[F_EMAX]*(1 + zE), vven0 = P[F_VVEN0]*(1 + zV);
    double rtisa = P[F_RTISA]*(1 + zR) + P[S_MRT]*N*P[F_RTISA];
    double pa = (S[VF_ART] - P[F_VART0])/P[F_CART];
    double pv = (S[VF_VEN] - vven0)/P[F_CVEN];
    double pt = (S[VF_TIS] - P[F_VTIS0])/P[F_CTIS];
    double pc = (S[VF_CER] - P[F_VCER0])/P[F_CCER];
    double pvl = (S[VF_VIL] - P[F_VVIL0])/P[F_CVIL];
    double ruma = rvar(0.5*(pvl + pa) - p_um, P[U_R0UMA], P[U_P0UMA], P[U_P1UMA], P[F_RUMA]);   /* B(1) */
    double rumv = rvar(0.5*(pvl + pv) - p_um, P[U_R0UMV], P[U_P0UMV], P[U_P1UMV], P[F_RUMV]);
    double ved = P[F_V0MIN] + pv/P[F_EMIN], vee = P[F_V0MAX] + pa/emax;                         /* A(9) */
    double hf = 0.5*(ved + vee), qco = (ved - vee)/T;                                            /* A(10) */
    double qv = (hf - S[HF_PREV])/dt, qin = qco + qv;                                            /* A(11) */
    double qtisa = (pa - pt)/rtisa, qtisv = (pt - pv)/P[F_RTISV];
    double qcera = (pa - pc)/S[RCERA], qcerv = (pc - pv)/P[F_RCERV];
    double quma = (pa - pvl)/ruma, qumv = (pvl - pv)/rumv;

    /* ---------- oxygen ---------- */
    double c_ma = S[MM_ART]/S[VM_ART], c_mv = S[MM_VEN]/S[VM_VEN], c_cv = S[MM_CV]/S[VM_CV];
    double c_tl = S[MM_TISL]/S[VM_TISL], c_tu = S[MM_TISU]/S[VM_TISU], c_mi = S[MM_IVS]/S[VM_IVS];
    double c_mh = S[MM_H]/S[HM_PREV], c_rd = S[MM_RAD]/S[VM_RAD], c_my = S[MM_MYO]/S[VM_MYO];
    double c_fa = S[MF_ART]/S[VF_ART], c_fv = S[MF_VEN]/S[VF_VEN], c_ft = S[MF_TIS]/S[VF_TIS];
    double c_fc = S[MF_CER]/S[VF_CER], c_fl = S[MF_VIL]/S[VF_VIL], c_fh = S[MF_H]/S[HF_PREV];
    double c_vr = S[MM_VR]/S[VM_VR], c_tn = S[MM_TISR]/S[VM_TISR];
    const double cm[9] = {c_ma, c_mv, c_cv, c_tl, c_tu, c_mi, c_mh, c_rd, c_my};
    const double cf[6] = {c_fa, c_fv, c_ft, c_fc, c_fl, c_fh};
    for (int j = 0; j < 9; j++) pg[j] = pO2_of(cm[j], ahbm, P[O_C1M], P[O_C2M], P[O_BETA], pg[j]);
    for (int j = 0; j < 6; j++) pg[9 + j] = pO2_of(cf[j], ahbf, P[O_C1F], P[O_C2F], P[O_BETA], pg[9 + j]);
#define UP(q, cx, cy) ((q) > 0 ? (q)*(cx) : (q)*(cy))
    double qd_pl = P[O_DPLAC]*(pg[5] - pg[13]), qd_lu = P[O_DLUNG]*(P[O_PAIR] - pg[2]);          /* A(16) */
    double qm_tl = fl*qtis_m, qm_tu = fu*qtis_m;                                                   /* constant uptake */
    double vo2_myo = myo*P[X_QO2MYO]*(1 + P[X_MYOWORK]*dp/70.0); if (pg[8] < 1.0) vo2_myo *= pg[8];
    /* [P] slow fetal oxygen-conserving response: peripheral (non-cerebral) uptake falls when the fetal
       arterial pO2 has been below its resting value for minutes (behavioural-state shift). 0 = off (Jongen). */
    double fcons = 1.0;
    if (P[X_FVO2_TAU] > 0 && P[X_FVO2_Y0] > 0) {
      double dfy = (P[X_FVO2_Y0] - S[YVO2])/P[X_FVO2_Y0]; if (dfy < 0) dfy = 0;
      fcons = 1 - P[X_FVO2_GAIN]*dfy; if (fcons < 1 - P[X_FVO2_MAX]) fcons = 1 - P[X_FVO2_MAX];
    }
    double qtisf = P[O_QTISF]*fcons;
    double qm_ft = pg[11] >= P[O_THTIS] ? qtisf : qtisf*pg[11]/P[O_THTIS];                       /* A(17) */
    double qm_fc = pg[12] >= P[O_THCER] ? P[O_QCERF] : P[O_QCERF]*pg[12]/P[O_THCER];
    /* [P] uteroplacental (trophoblast) O2 consumption drawn from the intervillous space, Michaelis-Menten */
    double vo2_plac = P[X_QO2PLAC] > 0 ? P[X_QO2PLAC]*pg[5]/(pg[5] + P[X_KMPLAC]) : 0.0;
    double fm_h_a = UP(qco_m, c_mh, c_ma), fm_c_h = UP(qin_m, c_cv, c_mh);
    double fm_a_tl = UP(qtl_a, c_ma, c_tl), fm_tl_v = UP(qtl_v, c_tl, c_mv);
    double fm_a_tu = UP(qtu_a, c_ma, c_tu), fm_tu_c = UP(qtu_v, c_tu, c_cv);
    double fm_a_r = UP(q_up, c_ma, c_rd), fm_r_i = UP(q_sp, c_rd, c_mi), fm_i_v = UP(qutv, c_mi, c_mv);
    double fm_r_m = UP(q_ma, c_rd, c_my), fm_m_v = UP(q_mv, c_my, c_mv), fm_l_r = UP(q_lr, c_mv, c_vr), fm_l_c = UP(q_az, c_mv, c_cv);
    double fm_r_c = UP(q_2, c_vr, c_cv), fm_a_tn = UP(qtn_a, c_ma, c_tn), fm_tn_r = UP(qtn_v, c_tn, c_vr);
    double ff_h_a = UP(qco, c_fh, c_fa), ff_v_h = UP(qin, c_fv, c_fh);
    double ff_a_t = UP(qtisa, c_fa, c_ft), ff_t_v = UP(qtisv, c_ft, c_fv);
    double ff_a_c = UP(qcera, c_fa, c_fc), ff_c_v = UP(qcerv, c_fc, c_fv);
    double ff_a_l = UP(quma, c_fa, c_fl), ff_l_v = UP(qumv, c_fl, c_fv);

    /* ---------- fetal regulation (unchanged Jongen) ---------- */
    double ca = cO2_of(pg[9], ahbf, P[O_C1F], P[O_C2F], P[O_BETA]);
    double rstar = P[F_RCERA]/((1 - P[G_GAMMA]) + P[G_GAMMA]*P[G_CREF]/ca);                       /* A(19) */
    if (rstar < 0.5*P[F_RCERA]) rstar = 0.5*P[F_RCERA];
    double rbs = gompertz(pa, P[G_ETA1B], P[G_ETA2B], P[G_RBMIN], P[G_RBMAX], P[G_YREFB]);
    double yrefc = P[G_YREFC] + (P[X_CAD_TAU] > 0 ? P[X_CAD_FRAC]*(S[YAD] - P[X_CAD_Y0]) : 0.0);       /* [X] resetting */
    double rcs = gompertz(pg[9], P[G_ETA1C], P[G_ETA2C], P[G_RCMIN], P[G_RCMAX], yrefc);
    double rb = P[G_TAURB] > 0 ? S[RB] : rbs;
    double rbN = rb + P[S_MRB]*N;
    double ev = P[G_WBV]*rbN + P[G_WCV]*S[RC] + P[S_MEV]*N;                                       /* A(22) */
    double es = -P[G_WBS]*rbN + P[G_WCS]*S[RC];
    bv[head] = ev; bs[head] = es;
#define DEL(buf, n) (buf[(head - (n) + nb) % nb])
    double eTv = DEL(bv, nTv), eTs = DEL(bs, nTs), eE = DEL(bs, nE), eR = DEL(bs, nR), eV = DEL(bs, nV);
    head = (head + 1) % nb;

    if (out_every > 0 && k % out_every == 0) {
      double *o = out + (size_t)rec*NOUT;
      o[0] = 60.0/T; o[1] = pa; o[2] = pg[9]; o[3] = q_sp; o[4] = qutv; o[5] = S[VM_IVS]; o[6] = pg[11]; o[7] = pg[12];
      o[8] = qtisa; o[9] = qcera; o[10] = quma; o[11] = qumv; o[12] = S[VF_VIL]; o[13] = rb; o[14] = S[RC];
      o[15] = p_ut; o[16] = es; o[17] = ev; o[18] = zTv; o[19] = zTs; o[20] = qco;
      o[21] = pa_m; o[22] = hr_m; o[23] = qco_m; o[24] = ved_m - vee_m; o[25] = p_cv; o[26] = pv_l; o[27] = q_2;
      o[28] = q_up; o[29] = p_rad; o[30] = q_ma; o[31] = q_mv; o[32] = p_myo; o[33] = pg[8]; o[34] = pg[0];
      o[35] = pg[5]; o[36] = pivs; o[37] = (pa_m - pv_l)/(q_up > 1e-9 ? q_up : 1e-9); o[38] = pg[13];
      o[39] = m_br; o[40] = vo2_myo; o[41] = p_im; o[42] = pg[10]; o[43] = p_dist;
      o[44] = q_1; o[45] = q_ov; o[46] = q_az; o[47] = p_vr; o[48] = qtl_a + q_up; o[49] = S[DVU]; o[50] = qtn_a; o[51] = cpe;
      o[52] = S[VM_ART]+S[VM_TISL]+S[VM_TISU]+S[VM_TISR]+S[VM_RAD]+S[VM_IVS]+S[VM_MYO]+S[VM_VEN]+S[VM_VR]+S[VM_CV]+S[HM_PREV];
      o[53] = qm_ft + qm_fc; o[54] = vo2_plac; o[55] = qd_pl;   /* [P] fetal VO2, trophoblast VO2, placental O2 flux */
      rec++;
    }

    /* ---------- Euler update ---------- */
    S[VM_ART] += dt*(qco_m - qtl_a - qtu_a - qtn_a - q_up);
    S[VM_TISR] += dt*(qtn_a - qtn_v);
    S[VM_VR] += dt*(qtn_v + q_lr - q_2);
    S[VM_TISL] += dt*(qtl_a - qtl_v);
    S[VM_TISU] += dt*(qtu_a - qtu_v);
    S[VM_RAD] += dt*(q_up - q_sp - q_ma);
    S[VM_IVS] += dt*(q_sp - qutv);
    S[VM_MYO] += dt*(q_ma - q_mv);
    S[VM_VEN] += dt*(qtl_v + qutv + q_mv - q_lr - q_az);
    S[VM_CV] += dt*(q_2 + q_az + qtu_v - qin_m);
    S[MM_ART] += dt*(fm_h_a - fm_a_tl - fm_a_tu - fm_a_tn - fm_a_r);
    S[MM_TISR] += dt*(fm_a_tn - fm_tn_r - fn*qtis_m);
    S[MM_VR] += dt*(fm_tn_r + fm_l_r - fm_r_c);
    S[MM_TISL] += dt*(fm_a_tl - fm_tl_v - qm_tl);
    S[MM_TISU] += dt*(fm_a_tu - fm_tu_c - qm_tu);
    S[MM_RAD] += dt*(fm_a_r - fm_r_i - fm_r_m);
    S[MM_IVS] += dt*(fm_r_i - fm_i_v - qd_pl - vo2_plac);
    S[MM_MYO] += dt*(fm_r_m - fm_m_v - vo2_myo);
    S[MM_VEN] += dt*(fm_tl_v + fm_i_v + fm_m_v - fm_l_r - fm_l_c);
    S[MM_CV] += dt*(fm_r_c + fm_l_c + fm_tu_c - fm_c_h + qd_lu);
    S[MM_H] += dt*(fm_c_h - fm_h_a);
    S[VF_ART] += dt*(qco - qtisa - qcera - quma);
    S[VF_TIS] += dt*(qtisa - qtisv);
    S[VF_CER] += dt*(qcera - qcerv);
    S[VF_VIL] += dt*(quma - qumv);
    S[VF_VEN] += dt*(qtisv + qcerv + qumv - qin);
    S[MF_ART] += dt*(ff_h_a - ff_a_t - ff_a_c - ff_a_l);
    S[MF_TIS] += dt*(ff_a_t - ff_t_v - qm_ft);
    S[MF_CER] += dt*(ff_a_c - ff_c_v - qm_fc);
    S[MF_VIL] += dt*(ff_a_l - ff_l_v + qd_pl);
    S[MF_VEN] += dt*(ff_t_v + ff_c_v + ff_l_v - ff_v_h);
    S[MF_H] += dt*(ff_v_h - ff_h_a);
    S[HM_PREV] = hm; S[HF_PREV] = hf;
    S[RCERA] += dt*(rstar - S[RCERA])/P[G_TAURC];                                                   /* A(18) */
    if (P[G_TAURB] > 0) S[RB] += dt*(rbs - S[RB])/P[G_TAURB];                                       /* A(20) */
    S[RC] += dt*(rcs - S[RC])/P[G_TAURCH];
    S[XTV] += dt*(eTv - xTv)/P[G_TAUTV];                                                            /* A(23) */
    S[XTS] += dt*(eTs - xTs)/P[G_TAUTS];
    S[XE] += dt*(eE - xE)/P[G_TAUE];
    S[XR] += dt*(eR - xR)/P[G_TAUR];
    S[XV] += dt*(eV - xV)/P[G_TAUV];
    S[XB] += dt*(pa_m - S[XB])/P[X_BR_TAU];                                                         /* [X] baroreflex */
    S[MBR] += dt*(clamp(1 + P[X_BR_GR]*err + P[X_CP_GR]*cpe, 0.5, 2.5) - S[MBR])/P[X_BR_TAUR];
    S[XCP] += dt*(p_cv - S[XCP])/P[X_BR_TAU];
    S[DVU] += dt*(br*(P[X_BR_GV]*err + P[X_CP_GV]*cpe) - S[DVU])/P[X_TAUVU];                       /* [P] */
    if (P[X_CAD_TAU] > 0) S[YAD] += dt*(pg[9] - S[YAD])/P[X_CAD_TAU];
    if (P[X_FVO2_TAU] > 0) S[YVO2] += dt*(pg[9] - S[YVO2])/P[X_FVO2_TAU];              /* [P] */
    if (!isfinite(S[VF_ART]) || !isfinite(S[VM_ART]) || !isfinite(T) || T <= 0 || S[VF_VIL] <= 0 || S[VM_IVS] <= 0 ||
        S[VM_MYO] <= 0 || S[VM_RAD] <= 0) { bad = 1; break; }
  }
  free(bv); free(bs);
  return bad;
}

int n_par(void) { return NPAR; }
int n_state(void) { return NSTATE; }
int n_out(void) { return NOUT; }
int n_in(void) { return NIN; }
