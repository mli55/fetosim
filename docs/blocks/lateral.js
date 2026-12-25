/* The left-lateral run uses model/posture/posture.c for the whole circulation.
   Geometry follows the volume balances there. The two IVC segments are in series,
   the ovarian/lumbar path bypasses the lower segment and the azygos bypasses both. */
function lateralModel(D, pipeline) {
  const p = D.params, charts = {};
  const file = 'model/posture/posture.c';
  const derived = 'Derived', base = 'Jongen A · Table 1b', assumed = 'Assumed', fit = 'Our fit · lateral';
  const rest = 'Resting state', lateralFlow = 'Derived · lateral';
  const fetalBase = 'Jongen A · Table 1a', regulation = 'Jongen A · Table 3', cordLaw = 'Jongen B · Table 1';
  const references = {
    [base]: 'jongen', [fetalBase]: 'jongen', [regulation]: 'jongen', 'A §2.4': 'jongen',
    [cordLaw]: 'jongenB', 'Jongen B · Eq. 3': 'jongenB', 'Derived · Jongen B': 'jongenB',
    'Carson 2019 · Eq. 8': 'carsonResistance',
    [fit]: 'trial', 'Our fit · supine': 'trial', [lateralFlow]: 'trial'
  };
  const par = (key, unit, source = derived) => [key, +p[key].toPrecision(5) + (unit ? ' ' + unit : ''), source];
  const res = key => par(key, 'mmHg·s/mL');
  const share = (key, value, source) => [key, (100 * value).toFixed(1) + '%', source];
  const add = (k, name, description, inputs, outputs, params, state, eq) =>
    ({k, n: k, name, description, in: inputs, out: outputs, par: params, st: state, eq, file});
  // Keep each bed's inflow, drainage and volume balance separate, as in posture.c.
  const bed = (key, name, shareName, fraction, description, pressure, inflow, outflow, symbol) =>
    add(key, name, description,
      [['map_m', 'arteries'], pressure], [inflow, outflow],
      [share(shareName, fraction, lateralFlow), par('M_RTISA', 'mmHg·s/mL', base), par('M_RTISV', 'mmHg·s/mL', base),
        par('X_RSYS', '×', fit), par('X_TISSCALE', '×'), par('M_CTIS', 'mL/mmHg', base),
        ...(key === 'legs' ? [['P_ref', p.X_MAPSET.toFixed(2) + ' mmHg', rest], ['P_zf', '5 mmHg', 'Carson 2019 · Eq. 8']] : [])],
      ['blood volume', 'oxygen mass'],
      `share = ${shareName}\nC = M_CTIS × share\nR_a = M_RTISA × X_RSYS × X_TISSCALE / share` +
      (key === 'legs' ? ' × (P_ref − P_zf) / (map_m − P_zf)' : '') +
      `\nR_v = M_RTISV × X_TISSCALE / share\n${inflow} = (map_m − pt_${symbol}) / R_a\n${outflow} = (pt_${symbol} − ${pressure[0]}) / R_v\ndV/dt = ${inflow} − ${outflow}`);
  const vein = (key, name, desc, ins, out, f, balance) => add(key, name, desc, ins, [out],
    [share(f, p[f] ?? 1 - p.X_FVEN_LOW - p.X_FVEN_REN, key === 'central' ? derived : assumed),
      par('M_CVEN', 'mL/mmHg', base), par('M_VVEN0', 'mL', base)],
    ['blood volume', 'oxygen mass'], `f = ${f}\n${out} = (V − f × M_VVEN0) / (f × M_CVEN)\n${balance}`);
  const path = (key, name, desc, start, end, q, r, multiplier) => {
    const params = [par(r, 'mmHg·s/mL', lateralFlow)];
    if (multiplier) params.push(par(multiplier, '×', 'Our fit · supine'));
    return add(key, name, desc, [start, end], [q], params, [],
      `${q} = (${start[0]} − ${end[0]}) / ${r}`);
  };
  const low = ['p_vl', 'lowerVeins'], renal = ['p_vr', 'renalVeins'], central = ['p_cv', 'central'];
  const mother = [
    add('arteries', 'Maternal arterial pressure', 'Arterial volume sets the pressure driving the three tissue beds and the uterine arteries.',
      [['qco_m','pump',1], ['q_upper','upper'], ['q_ren','renalBed'], ['q_low','legs'], ['q_ut','radial']], ['map_m'],
      [par('M_CART', 'mL/mmHg', base), par('M_VART0', 'mL', base)], ['arterial volume'],
      'map_m = (arterial volume − M_VART0) / M_CART\ndV/dt = qco_m − q_upper − q_ren − q_low − q_ut'),
    add('pump', 'Maternal heart', 'The heart beats at the rate set by the arterial baroreflex. Arterial and central venous pressures determine stroke volume.',
      [central, ['map_m','arteries'], ['hr_m','arterialReflex']], ['hr_m', 'qco_m', 'sv_m', 'qin_m'],
      [par('M_EMIN', 'mmHg/mL', base), par('M_EMAX', 'mmHg/mL', base), par('M_V0MIN','mL',base), par('M_V0MAX','mL',base)],
      ['heart volume'], 'sv_m = (M_V0MIN + p_cv / M_EMIN) − (M_V0MAX + map_m / M_EMAX)\nqco_m = sv_m × hr_m / 60\nqin_m = qco_m + change in heart volume / dt'),
    add('mhr', 'Maternal heart rate', 'The model reports the same rate that the maternal heart uses to calculate cardiac output.',
      [['hr_m', 'pump']], ['hr_m'], [], [], 'MHR = hr_m'),
    bed('upper', 'Upper body', '1 − X_FLOW_LOW − X_FLOW_REN', 1 - p.X_FLOW_LOW - p.X_FLOW_REN,
      'Upper-body blood enters the central veins, bypassing both IVC sites.', central, 'q_upper', 'qtu_v', 'u'),
    bed('renalBed', 'Renal-level tissue', 'X_FLOW_REN', p.X_FLOW_REN,
      'This group adds blood between the two IVC measurement sites.', renal, 'q_ren', 'qtn_v', 'n'),
    bed('legs', 'Legs and pelvis', 'X_FLOW_LOW', p.X_FLOW_LOW,
      'Leg and pelvic blood enters below both IVC sites. The uterus has a separate supply.', low, 'q_low', 'qtl_v', 'l'),
    add('bif', 'Aortic bifurcation', 'The solver adds the leg and pelvic inflow to the uterine inflow. It reports this sum as an output.',
      [['q_low', 'legs'], ['q_ut', 'radial']], ['q_bif'], [], [], 'q_bif = q_low + q_ut'),
    vein('lowerVeins', 'Lower-body veins', 'Venous flow from the legs and pelvis, the placental IVS and the uterine muscle enters one compartment. Its volume sets the pressure for the next step.',
      [['qtl_v', 'legs'], ['q_utv', 'ivs'], ['q_mv', 'myo'], ['q_orig','lowerIVC'], ['q_ov','ov'], ['q_az','azygos']], 'p_vl', 'X_FVEN_LOW',
      'dV/dt = qtl_v + q_utv + q_mv − q_orig − q_ov − q_az'),
    path('lowerIVC', 'Lower IVC', 'The inferior vena cava carries blood from the lower veins to the junction with the renal veins.', low, renal, 'q_orig', 'X_RIVC1', 'X_K1'),
    path('ov', 'Ovarian and lumbar veins', 'One combined pathway runs parallel to the lower IVC. The two veins have no separate flow estimates.', low, renal, 'q_ov', 'X_ROV'),
    vein('renalVeins', 'Renal-level veins', 'Blood from the lower IVC, the ovarian and lumbar route, and the renal-level tissue joins here.',
      [['q_orig', 'lowerIVC'], ['q_ov', 'ov'], ['qtn_v', 'renalBed'], ['q_ivc', 'upperIVC']], 'p_vr', 'X_FVEN_REN',
      'dV/dt = qtn_v + q_orig + q_ov − q_ivc'),
    path('upperIVC', 'Upper IVC', 'Above the renal veins the IVC carries the combined flow into the central veins.', renal, central, 'q_ivc', 'X_RIVC2', 'X_K2'),
    path('azygos', 'Azygos vein', 'The azygos route bypasses both IVC segments and drains into the central veins. The model includes the superior vena cava in this central compartment.', low, central, 'q_az', 'X_RAZ'),
    vein('central', 'Central veins', 'The upper body, upper IVC and azygos route return blood to the heart through this compartment.',
      [['qtu_v', 'upper'], ['q_ivc', 'upperIVC'], ['q_az', 'azygos'], ['qin_m', 'pump']], 'p_cv',
      '1 − X_FVEN_LOW − X_FVEN_REN',
      'dV/dt = qtu_v + q_ivc + q_az − qin_m'),
    add('arterialReflex', 'Arterial baroreflex', `When filtered arterial pressure falls below its resting value, the maternal heart speeds up. We fit a gain of ${p.X_BR_GHR.toFixed(2)} bpm/mmHg to the supine heart rate rise in Jeffreys 2006 and assume a ${p.X_BR_TAU} s response time.`,
      [['map_m', 'arteries', 1]], ['hr_m'], [par('X_MAPSET', 'mmHg', rest), par('X_HRM0', 'bpm', base), par('X_BR_GHR', 'bpm/mmHg', 'Our fit · supine'),
        par('X_BR_TAU', 's', assumed), par('X_HRMIN','bpm',assumed), par('X_HRMAX','bpm',assumed)],
      ['filtered arterial pressure'], 'X_BR_TAU × d(filtered MAP)/dt = map_m − filtered MAP\nerr = X_MAPSET − filtered MAP\nhr_m = clamp(X_HRM0 + X_BR_GHR × err, X_HRMIN, X_HRMAX)'),
  ];
  const radial = add('radial', 'Uterine arteries', 'The uterine, arcuate and radial arteries feed a common node. Flow splits between the spiral arteries and the uterine muscle.',
    [['map_m', 'arteries'], ['q_ivs','ivs'], ['q_ma','myo']], ['q_ut', 'p_rad'], [res('X_RUA'), res('X_RRAD'), par('X_RUT_SUP', '×', 'Our fit · supine'), par('X_CRAD', 'mL/mmHg', assumed), par('X_VRAD0', 'mL', assumed), par('X_KRAD', '', 'Fixed')], ['radial blood volume'],
    'q_ut = (map_m − p_rad) / (X_RUA + X_RRAD)\ndV_rad/dt = q_ut − q_ivs − q_ma');
  const myo = add('myo', 'Myometrium', 'The uterine muscle has its own blood volume and oxygen use. This branch returns blood to the lower veins without passing through the placenta.',
    [['p_rad', 'radial'], ['p_ut', 'f2'], low], ['q_ma', 'q_mv'], [res('X_RMA'), res('X_RMV'), par('X_CMYO','mL/mmHg',assumed), par('X_VMYO0','mL',assumed), par('X_KMYO','',assumed), par('X_QO2MYO', 'mL O₂/s', assumed)],
    ['muscle blood volume', 'oxygen mass'], 'q_ma = (p_rad − p_myo) / muscle arterial resistance\nq_mv = (p_myo − p_vl) / muscle venous resistance\ndV_myo/dt = q_ma − q_mv');
  const ivs = add('ivs', 'Spiral arteries and intervillous space', 'Spiral arteries bring maternal blood into the intervillous space (IVS). Uterine veins drain it into the lower veins. Oxygen crosses into fetal blood at the villi.',
    [['p_rad', 'radial'], ['p_ut', 'f2'], low], ['q_ivs', 'q_utv', 'po2_ivs'], [res('X_RSP'), par('IVS_VMAX', 'mL', 'Derived · Jongen B'), par('M_RUTV', 'mmHg·s/mL', base)],
    ['v_ivs', 'oxygen mass'], 'q_ivs = (p_rad − p_ivs) / X_RSP\nq_utv = (p_ivs − p_vl) / uterine venous resistance\ndv_ivs/dt = q_ivs − q_utv');
  const oxygen = add('oxygen', 'Placental oxygen exchange', 'The difference in oxygen partial pressure drives transfer across the placenta. Maternal and fetal blood stay separate.',
    [['po2_ivs', 'ivs'], ['po2_uv', 'circ']], ['qd_plac', 'po2_a', 'c_a'],
    [par('O_DPLAC', 'mL O₂/(s·mmHg)', 'Derived · Jongen B')], ['oxygen mass in each compartment'],
    'qd_plac = O_DPLAC × (po2_ivs − po2_uv)');
  // The current solver shares the fetal equations with Jongen. Read the
  // parameter values from this run, including its slow oxygen adaptation.
  const cord = add('cord', 'Cord compression', '', [['p_ut', 'f2'], ['ptm_a', 'circ', 1], ['p_vil', 'circ', 1], ['p_v', 'circ', 1]],
    ['R_uma', 'R_umv'], [par('S_WUM', '', 'Fixed'), par('S_PREST', 'mmHg', 'A §2.4'),
      ...['UMA', 'UMV'].flatMap(id => [par('F_R' + id, 'mmHg·s/mL', fetalBase), par('U_R0' + id, 'mmHg·s/mL', cordLaw),
        par('U_P0' + id, 'mmHg', cordLaw), par('U_P1' + id, 'mmHg', cordLaw)])], [],
    'p_um = S_WUM × (p_ut − S_PREST)\nR_uma = rvar(½(p_vil + ptm_a) − p_um, U_R0UMA, U_P0UMA, U_P1UMA, F_RUMA)\nR_umv = rvar(½(p_vil + p_v) − p_um, U_R0UMV, U_P0UMV, U_P1UMV, F_RUMV)');
  const circulation = add('circ', 'Fetal circulation', '',
    [['R_uma', 'cord'], ['R_umv', 'cord'], ['R_cera', 'brain', 1], ['T', 'heart', 1], ['z_E', 'effectors', 1], ['z_R', 'effectors', 1], ['z_V', 'effectors', 1]],
    ['ptm_a', 'p_v', 'p_vil', 'po2_uv', 'q_uma', 'q_umv', 'q_cera'],
    [par('F_CART', 'mL/mmHg', fetalBase), par('F_VART0', 'mL', fetalBase), par('F_CVEN', 'mL/mmHg', fetalBase),
     par('F_VVEN0', 'mL', fetalBase), par('F_CVIL', 'mL/mmHg', fetalBase), par('F_VVIL0', 'mL', fetalBase)],
    ['VF_ART', 'VF_VEN', 'VF_TIS', 'VF_CER', 'VF_VIL'],
    'ptm_a = (VF_ART − F_VART0) / F_CART\np_v = (VF_VEN − F_VVEN0 × (1 + z_V)) / F_CVEN\np_vil = (VF_VIL − F_VVIL0) / F_CVIL\nq_uma = (ptm_a − p_vil) / R_uma\nq_umv = (p_vil − p_v) / R_umv\nq_cera = (ptm_a − cerebral pressure) / R_cera\nq_co = (V_ed − V_es) / T');
  const receptor = (chemo) => {
    const id = chemo ? 'C' : 'B', r = chemo ? 'r_c' : 'r_b', input = chemo ? 'po2_a' : 'ptm_a';
    const tau = chemo ? 'G_TAURCH' : 'G_TAURB', ref = chemo ? 'y_ref' : 'G_YREFB';
    const a = 'G_ETA1' + id, b = 'G_ETA2' + id, lo = 'G_R' + id + 'MIN', hi = 'G_R' + id + 'MAX';
    const params = [par(a, '', 'Jongen B · Eq. 3'), par(b, '/mmHg', regulation), par(lo, '', regulation), par(hi, '', regulation),
      par('G_YREF' + id, 'mmHg', regulation), par(tau, 's', regulation)];
    if (chemo) params.push(par('X_CAD_TAU', 's', 'Assumed'), par('X_CAD_FRAC', '', 'Assumed'), par('X_CAD_Y0', 'mmHg', rest));
    const reset = chemo ? 'X_CAD_TAU × dYAD/dt = po2_a − YAD\ny_ref = G_YREFC + X_CAD_FRAC × (YAD − X_CAD_Y0)\n' : '';
    return add(chemo ? 'chemo' : 'baro', chemo ? 'Chemoreceptor' : 'Baroreceptor', '',
      [[input, chemo ? 'oxygen' : 'circ']], [r], params, chemo ? [r, 'YAD'] : [r],
      reset + `${r}* = ${lo} + (${hi} − ${lo}) × exp(${a} × exp(${b} × (${input} − ${ref})))\n${tau} × d${r}/dt = ${r}* − ${r}`);
  };
  const brain = add('brain', 'Brain autoregulation', '', [['c_a', 'oxygen']], ['R_cera'],
    [par('F_RCERA', 'mmHg·s/mL', fetalBase), par('G_GAMMA','',regulation), par('G_CREF','mL O₂/mL',regulation),
      par('G_TAURC','s',regulation)], ['R_cera'],
    'R* = max(F_RCERA / 2, F_RCERA / (1 − G_GAMMA + G_GAMMA × G_CREF / c_a))\nG_TAURC × dR_cera/dt = R* − R_cera');
  const reflex = add('reflex', 'Vagal and sympathetic', '', [['r_b', 'baro'], ['r_c', 'chemo']], ['e_v', 'e_s'],
    ['G_WBV','G_WCV','G_WBS','G_WCS'].map(key => par(key, '', regulation)), [],
    'e_v = G_WBV × r_b + G_WCV × r_c\ne_s = −G_WBS × r_b + G_WCS × r_c');
  const effectors = add('effectors', 'Effectors', '', [['e_v', 'reflex'], ['e_s', 'reflex']], ['z_tv', 'z_ts', 'z_E', 'z_R', 'z_V'],
    [par('S_GAIN', '', 'Fixed'), ...['TV','TS','E','R','V'].flatMap(i => [
      par('G_D'+i, 's', regulation), par('G_TAU'+i, 's', regulation), par('G_K'+i, '', regulation)])],
    ['XTV','XTS','XE','XR','XV'],
    'G_TAUTV × dXTV/dt = e_v(t − G_DTV) − XTV\nG_TAUTS × dXTS/dt = e_s(t − G_DTS) − XTS\nz_tv = S_GAIN × G_KTV × XTV\nz_ts = S_GAIN × G_KTS × XTS\nz_E = S_GAIN × G_KE × XE\nz_R = S_GAIN × G_KR × XR\nz_V = S_GAIN × G_KV × XV');
  const heart = add('heart', 'Heart period', '', [['z_tv', 'effectors'], ['z_ts', 'effectors']], ['T'],
    [par('F_TREF', 's', fetalBase)], [], 'T = F_TREF × (1 + z_tv − z_ts)');
  const fhr = add('fhr', 'Fetal heart rate', '', [['T', 'heart']], ['fhr'], [], [], 'fhr = 60 / T');
  for (const b of pipeline) delete b.fn;
  pipeline[0].in = [['toco_4hz', 'synthetic TOCO']];
  pipeline[1].par[0] = ['a', '1', 'Fixed'];
  const parts = [
    ['mother', 1, mother], ['uterus', 2, [...pipeline, myo]], ['spiral', 3, [radial, ivs]],
    ['placenta', 4, [oxygen]], ['cord', 5, [cord]],
    ['heart', 6, [circulation, brain, reflex, effectors, heart, fhr]],
    ['baro', 7, [receptor(false)]], ['chemo', 8, [receptor(true)]]
  ];
  // Structural provenance is distinct from the sources of the constants.
  const layout = {
    upper: 'tissue', renalBed: 'tissue', legs: 'tissue',
    lowerIVC: 'veins', upperIVC: 'veins', ov: 'veins', azygos: 'veins',
    lowerVeins: 'veins', renalVeins: 'veins', central: 'veins'
  };
  const origins = {
    tissue: ['Our three-way split of Jongen’s maternal tissue bed', 'jongen'],
    veins: ['Venous layout adapted from Carson 2019', 'carsonNetwork']
  };
  for (const b of mother) b.origin = origins[layout[b.k]];

  // Each displayed signal is sampled from this same simulation, except the shared TOCO input.
  function signal(k, unit, ...series) {
    charts[k] = {unit, s: series.map(([key, label]) => [key, D.t, label])};
  }
  charts.toco = {unit: 'TOCO units', s: [['toco', D.t.slice(0, D.toco.length), 'Synthetic TOCO'], ['bins', D.tb, '2-second bins']]};
  signal('put', 'mmHg', ['p_ut', 'Uterine pressure']);
  signal('arteries', 'mmHg', ['map_m', 'Maternal arterial pressure']);
  signal('mhr', 'bpm', ['hr_m', 'Maternal heart rate']);
  signal('pump', 'mL/s', ['qco_m', 'Cardiac output']);
  signal('upper', 'mL/s', ['q_upper', 'Upper-body inflow']);
  signal('renalBed', 'mL/s', ['q_ren', 'Renal-level tissue inflow']);
  signal('bif', 'mL/s', ['q_bif', 'Flow at the aortic bifurcation']);
  signal('legs', 'mL/s', ['q_low', 'Leg and pelvic inflow']);
  signal('lowerVeins', 'mmHg', ['p_vl', 'Lower venous pressure']);
  signal('lowerIVC', 'mL/s', ['q_orig', 'IVC flow at origin']);
  signal('ov', 'mL/s', ['q_ov', 'Ovarian and lumbar flow']);
  signal('renalVeins', 'mmHg', ['p_vr', 'Venous pressure at renal level']);
  signal('upperIVC', 'mL/s', ['q_ivc', 'IVC flow above the renal veins']);
  signal('azygos', 'mL/s', ['q_az', 'Azygos flow']);
  signal('central', 'mmHg', ['p_cv', 'Central venous pressure']);
  signal('arterialReflex', 'bpm', ['hr_m', 'Maternal heart rate']);
  signal('radial', 'mL/s', ['q_ut', 'Uterine inflow']);
  signal('myo', 'mL/s', ['q_ma', 'Muscle inflow'], ['q_mv', 'Muscle outflow']);
  signal('ivs', 'mL/s', ['q_ivs', 'Spiral artery inflow'], ['q_utv', 'Uterine vein outflow']);
  signal('oxygen', 'mL O₂/s', ['qd_plac', 'Placental oxygen transfer']);
  signal('cord', 'mL/s', ['q_uma', 'Umbilical arterial flow'], ['q_umv', 'Umbilical venous flow']);
  signal('circ', 'mmHg', ['ptm_a', 'Fetal arterial pressure']);
  signal('brain', 'mL/s', ['q_cera', 'Cerebral artery inflow']);
  signal('baro', '', ['r_b', 'Baroreceptor activity']);
  signal('chemo', '', ['r_c', 'Chemoreceptor activity']);
  signal('reflex', '', ['e_v', 'Vagal signal'], ['e_s', 'Sympathetic signal']);
  signal('effectors', '', ['z_tv', 'Vagal effect'], ['z_ts', 'Sympathetic effect']);
  // The solver exports 60/T. Invert the same series to show the period in seconds.
  D.T = D.fhr.map(rate => +(60 / rate).toFixed(5));
  signal('heart', 's', ['T', 'Fetal heart period']);
  signal('fhr', 'bpm', ['fhr', 'Fetal heart rate']);

  // Each side has its own reading order. Matching pressure and oxygen inputs
  // link the two sides without drawing a blood vessel across the placenta.
  // These tags describe potential measurements at a site. They do not
  // substitute a recording for any of the simulated signals.
  const io = {toco: 'TOCO', mhr: 'MHR', fhr: 'FHR'};
  const omega = {
    arteries: 'Maternal blood pressure',
    upper: 'Upper-body blood flow and maternal SpO₂',
    radial: 'Uterine blood flow',
    ivs: 'Uterine StO₂, a tissue measurement related to local oxygenation',
    myo: 'Contraction timing from uterine EMG'
  };
  // The three tissue beds share arterial pressure. The aortic readout sits
  // beside its two inputs, above the uterine branches.
  // Interior blocks share one width. Keep the three signal ports outside the frame.
  const blockWidth = 200;
  const maternal = [
    ['toco', 4,500,'TOCO input',154],
    ['put',220,500,'Uterine pressure'],
    ['arteries',220,146,'Arterial pressure'],
    ['arterialReflex',790,70,'Baroreflex'],
    ['upper',524,146,'Upper body'],
    ['renalBed',524,222,'Renal-level tissue'],
    ['legs',524,298,'Legs & pelvis'],
    ['radial',292,424,'Uterine arteries'],
    ['bif',292,348,'Aortic bifurcation'],
    ['myo',648,424,'Myometrium'],
    ['ivs',648,500,'Placental IVS'],
    ['lowerVeins',790,298,'Lower veins'],
    ['lowerIVC',1058,298,'Lower IVC'],
    ['ov',1058,374,'Ovarian / lumbar'],
    ['renalVeins',1322,222,'Renal junction'],
    ['upperIVC',1580,222,'Upper IVC'],
    ['azygos',1322,450,'Azygos vein'],
    ['central',1580,146,'Central veins'],
    ['pump',1580,70,'Maternal heart'],
    ['mhr',1840,70,'MHR output',156]
  ];
  const fetalNodes = [
    ['cord',220,740,'Umbilical cord'],
    ['circ',648,740,'Fetal vessels'],
    ['oxygen',648,588,'O₂ exchange'],
    ['chemo',968,588,'Chemoreceptor'],
    ['brain',968,664,'Brain'],
    ['baro',968,740,'Baroreceptor'],
    ['reflex',1276,664,'Autonomic'],
    ['effectors',1580,664,'Effectors'],
    ['heart',1580,588,'Fetal heart'],
    ['fhr',1840,588,'FHR output',156]
  ];
  // Two signals can travel to the same set of blocks. Label each source
  // before the shared line and draw a single arrow into each destination.
  // An edge lists its sources first, then the destination.
  const stems = [
    ['art','arteries upper renalBed legs','M420 146 H490','map_m',455,136],
    ['signal','arteries renalBed legs','M490 146 V222'],
    ['signal','arteries legs','M490 222 V298'],
    ['art','radial myo ivs','M492 424 H566 V462','p_rad',536,411],
    ['signal','put myo ivs','M420 500 H566 V462','p_ut',491,488],
    ['signal','put radial myo ivs','M566 462 H610'],
    ['ven','lowerVeins lowerIVC ov azygos','M990 298 H1024','p_vl',1024,284],
    ['ven','lowerVeins ov azygos','M1024 298 V374'],
  ];
  const maternalEdges = [
    ['art','arteries pump','M310 120 V27 H1666 V44','map_m',1540,19,'paired', ['qco_m',464,19]],
    ['feedback','arteries arterialReflex','M360 122 V70 H788','map_m',594,60],
    ['signal','arterialReflex pump','M990 70 H1578','hr_m',1285,60],
    ['signal','pump mhr','M1780 70 H1838','hr_m',1810,60],
    ['signal','arteries upper','M490 146 H522'],
    ['signal','arteries renalBed','M490 222 H522'],
    ['signal','arteries legs','M490 298 H522'],
    ['art','arteries radial','M252 170 V424 H290','map_m',227,296],
    ['ven','upper central','M724 146 H1578','qtu_v',1152,137],
    ['ven','renalBed renalVeins','M724 222 H1320','qtn_v',1023,213],
    ['ven','legs lowerVeins','M724 298 H788','qtl_v',757,288],
    // The aortic readout sums the two arterial inflows.
    ['signal','legs bif','M624 322 V360 H494','q_low',559,350],
    ['signal','radial bif','M392 400 V374','q_ut',436,393],
    // The ovarian/lumbar branch rejoins the IVC at renal level. The azygos bypasses both segments.
    ['ven','lowerVeins lowerIVC','M1024 298 H1056'],
    ['ven','lowerVeins ov','M1024 374 H1056'],
    ['ven','lowerVeins azygos','M1024 374 V450 H1320','p_vl',1173,441],
    ['ven','lowerIVC renalVeins','M1258 298 H1372 V248','q_orig',1315,289],
    ['ven','ov renalVeins','M1258 374 H1472 V248','q_ov',1365,365],
    ['ven','renalVeins upperIVC','M1522 222 H1578','p_vr',1551,212],
    ['ven','upperIVC central','M1680 198 V172','q_ivc',1730,191],
    ['ven','azygos central','M1522 450 H1796 V146 H1782','q_az',1658,441],
    ['ven','central pump','M1692 122 V96','p_cv',1735,115],
    ['signal','toco put','M158 500 H218','bins',189,490],
    ['signal','radial put myo','M610 462 V424 H646'],
    ['signal','radial put ivs','M610 462 V500 H646'],
    ['ven','myo lowerVeins','M748 400 V374 H850 V324','q_mv',799,365],
    ['ven','ivs lowerVeins','M848 500 H940 V324','q_utv',894,491]
  ];
  const fetalEdges = [
    ['signal','cord circ','M422 740 H646','R_uma, R_umv',534,731,'paired', ['ptm_a, p_v, p_vil',534,765]],
    ['signal','circ oxygen','M748 716 V614','po2_uv',688,670],
    ['signal','oxygen brain','M848 601 H908 V664 H966','c_a',878,642],
    ['feedback','brain circ','M1068 688 V702 H816 V714','R_cera',922,693],
    ['signal','oxygen chemo','M848 575 H966','po2_a',908,563],
    ['signal','circ baro','M848 740 H966','ptm_a',908,731],
    ['signal','chemo reflex','M1168 588 H1222 V650 H1274','r_c',1262,626],
    ['signal','baro reflex','M1168 740 H1222 V678 H1274','r_b',1262,715],
    ['signal','reflex effectors','M1476 664 H1578','e_v, e_s',1528,685],
    ['signal','effectors heart','M1680 640 V614','z_tv, z_ts',1605,633],
    ['signal','heart fhr','M1780 588 H1838','T',1810,578],
    ['feedback','effectors circ','M1680 688 V786 H816 V766','z_E, z_R, z_V',1376,777],
    ['feedback','heart circ','M1744 612 V626 H1796 V816 H682 V766','T',1376,807]
  ];
  function svg(labels) {
    const names = Object.fromEntries(parts.flatMap(([, , bs]) => bs.map(b => [b.k, b.name])));
    const markers = ['art','ven','signal','feedback'].map(kind => `<marker class="${kind}" id="bk-${kind}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="5" markerHeight="5" orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10Z" fill="var(--wire)"/></marker>`).join('');
    function node([k,x,y,title,w = blockWidth]) {
      const tag = io[k] ? 'io-site' : omega[k] ? 'omega-site' : '';
      const height = 48;
      return `<g class="nd ${tag}" data-k="${k}" tabindex="0" aria-label="${labels[k]} · ${names[k]}">
        <rect x="${x}" y="${y-height/2}" width="${w}" height="${height}" rx="8"/>
        <text class="nt" x="${x+w/2}" y="${y}">${title}</text></g>`;
    }
    function edge([kind,keys,d,label,x,y,mode = '',back], layer = '', stem = false) {
      const end = stem ? '' : ` marker-end="url(#bk-${kind})"`;
      // One route for reciprocal signals. Each end has its own variable label.
      const start = back ? ` marker-start="url(#bk-feedback)"` : '';
      const text = (value, tx, ty) => `<text class="wire-label" x="${tx}" y="${ty}">${value}</text>`;
      const tag = (label ? text(label,x,y) : '') + (back ? text(...back) : '');
      return `<g class="edge ${kind} ${layer} ${mode}" data-${stem ? 'stem' : 'ends'}="${keys}"><path d="${d}"${start}${end}/>${tag}</g>`;
    }
    const maternalEdge = (e, stem) => {
      const previous = previousEdges.has(e[1]) ? 'from-previous' : '';
      const jongen = e[1] === 'arteries pump' ? 'from-jongen' : '';
      const updated = e[1].split(' ').every(k => highlights.updated.has(k)) ? 'from-updated' : '';
      return edge(e, [previous, jongen, updated].filter(Boolean).join(' '), stem);
    };
    const bridge = (from, d, x, y, label) => `<g class="cross-side signal" data-ends="${from}">
      <path class="bridge-gap" d="${d}"/>
      <path d="${d}" marker-end="url(#bk-signal)"/>
      <text class="wire-label" x="${x}" y="${y}">${label}</text></g>`;
    // Independent side SVGs share the model's scale and baseline. The only
    // elements that cross the model boundary are the three signal connectors.
    const ports = (x, label, nodes) => `<svg class="bkflow lateral" role="group" aria-label="${label}" viewBox="${x} 0 190 836">${nodes.map(node).join('')}</svg>`;
    const internal = nodes => nodes.filter(([k]) => !io[k]).map(node).join('');
    const model = `<svg class="bkflow lateral" viewBox="190 0 1620 836" role="group" aria-label="Maternal and fetal circulation in the left lateral position">
      <defs>${markers}</defs>
      <g class="mother-side" role="group" aria-label="Mother">
        <text class="side-name" x="210" y="38">Mother</text>
        ${stems.map(e => maternalEdge(e,true)).join('')}
        ${maternalEdges.map(e => maternalEdge(e,false)).join('')}
        ${[[490,146], [490,222], [1024,298], [1024,374], [566,462], [610,462]].map(([x,y]) =>
          `<circle class="junction" cx="${x}" cy="${y}" r="3.5"/>`).join('')}
        ${internal(maternal)}
      </g>
      <g class="fetal-side" role="group" aria-label="Fetus">
        <path class="side-divider" d="M210 544 H1790"/>
        <text class="side-name" x="210" y="592">Fetus</text>
        ${fetalEdges.map(e => edge(e,'from-jongen')).join('')}
        ${internal(fetalNodes)}
      </g>
      ${bridge('put cord','M350 524 V714',396,639,'p_ut')}
      ${bridge('ivs oxygen','M748 524 V562',810,550,'po2_ivs')}
      <g class="reference-link jongen-link signal">
        <path d="M252 170 V386 H620 V487 H646" marker-end="url(#bk-signal)"/>
      </g>
    </svg>`;
    return {
      input: ports(0, 'Input', maternal.filter(([k]) => k === 'toco')),
      model,
      outputs: ports(1810, 'Outputs', [...maternal, ...fetalNodes].filter(([k]) => k === 'mhr' || k === 'fhr'))
    };
  }
  // Previous highlights shared functions. The updated circulation adds the
  // regional beds and venous paths and reuses the heart with new venous inputs.
  const fetalKeys = fetalNodes.map(([k]) => k);
  const previous = new Set(['arteries', 'pump', 'mhr', 'arterialReflex',
    'toco', 'put', 'radial', 'ivs', ...fetalKeys]);
  const highlights = {
    jongen: new Set(['arteries', 'pump', 'ivs', ...fetalKeys]),
    previous,
    updated: new Set(maternal.map(([k]) => k).filter(k => k === 'pump' || !previous.has(k)))
  };
  const previousEdges = new Set(['arteries arterialReflex', 'arterialReflex pump',
    'arteries pump', 'pump mhr', 'toco put', 'put myo ivs', 'radial myo ivs',
    'put radial myo ivs', 'radial put ivs', 'arteries radial']);
  return {parts, charts, svg, highlights, omega, io, references, order: [...maternal, ...fetalNodes].map(n => n[0])};
}
