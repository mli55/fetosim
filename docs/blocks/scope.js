/* Posture is a separate study. Only the links depend on the contraction blocks in view.
   The evidence and diagram marks use scope.json. */
const postureScope = (function () {
  "use strict";
  const {groups, sources, flowStudies, steps, labels, heartRates, metrics} = JSON.parse(document.getElementById('bk-scope').textContent);
  const trial = JSON.parse(document.getElementById('bk-posture_check').textContent);
  const flows = Object.fromEntries(trial.rows.map(row => [row.signal, row]));
  const ratesFor = step => step.trial ? trial.heartRates : heartRates;
  const delta = pair => pair[1] - pair[0];
  const signed = value => (value < 0 ? '−' : '+') + Math.abs(value).toFixed(2);
  const dialog = document.getElementById('ps-detail-dialog');
  const byId = Object.fromEntries(groups.map(g => [g.id, g]));
  const text = s => String(s).replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;');
  // Stroke shapes survive monochrome printing even with backgrounds disabled.
  const symbols = {
    checked: '<circle cx="10" cy="10" r="8"/><path d="m6 10 3 3 5-6"/>',
    assumed: '<path d="m10 1 9 9-9 9-9-9z M6 9q2-2 4 0t4 0 M6 12q2-2 4 0t4 0"/>',
    ruled: '<circle cx="10" cy="10" r="8"/><path d="M4.4 15.6 15.6 4.4"/>',
    planned: '<path d="M2 2H18V18H2Z" stroke-dasharray="4 4"/><path d="M10 6v8 M6 10h8"/>',
    outside: '<path d="M2.5 2.5H17.5V17.5H2.5Z"/><path d="M6 10h8"/>',
    deferred: '<circle cx="10" cy="10" r="8"/><path d="M8 7v6 M12 7v6"/>',
    data: '<path d="M10 2 19 18H1z M10 8v4 M10 15v.1"/>'
  };
  const mark = id => `<svg class="ps-mark ps-${id}" viewBox="0 0 20 20" aria-hidden="true">${symbols[id]}</svg>`;
  const label = g => `<span class="ps-label ps-${g.id}">${mark(g.id)}${text(g.label)}</span>`;
  const link = (g, name) => `<button type="button" class="ps-link" data-study="${g.id}" aria-haspopup="dialog">${mark(g.id)}${text(name)}</button>`;

  function citations(refs) {
    if (!refs) return '';
    return `<div class="ps-refs">${refs.map(ref => {
      const [key, detail] = Array.isArray(ref) ? ref : [ref];
      const [name, url] = sources[key];
      const title = text(name + (detail ? ' · ' + detail : ''));
      return url ? `<a href="${url}">${title}</a>` : `<span>${title}</span>`;
    }).join('')}</div>`;
  }

  // Fit and validation are specific to a run. In the optional fit, aortic flow changes roles.
  const metricFor = (id, run) => {
    const m = metrics[id];
    return run === 'extra' ? {...m, ...m.extra} : m;
  };
  function modelReading(m) {
    const suffix = m.use === 'fit' ? ' (fitted)' : m.input ? ' input' : '';
    return reading(m.model, m.unit) + suffix;
  }
  function table({heading, rows, metrics: ids, optionalFit, studies}) {
    if (ids) {
      rows = ids.map(id => {
        const m = metrics[id];
        return [m.name, m.measured, modelReading(m)];
      });
    }
    if (optionalFit) {
      rows = [[`Legs and uterus ${metrics.resistance.model}`,
        ...optionalFit.map(id => modelReading(metricFor(id, 'extra')))], ...rows];
    }
    const cell = v => '<td>' + text(v) + '</td>';
    const row = ([key, ...values]) => `<tr><th scope="row">${studies ? paper(key) : text(key)}</th>${values.map(cell).join('')}</tr>`;
    return `<table><thead><tr>${heading.map(h => `<th scope="col">${text(h)}</th>`).join('')}</tr></thead>
      <tbody>${(studies || rows).map(row).join('')}</tbody></table>`;
  }

  function oxygenPlot({label, limit, interval}) {
    const oxygen = metrics.saturation;
    const values = [['Earlier fit', oxygen.extra.model], ['Equilibrium', limit], ['MRI', oxygen.measured]];
    const [lo, hi] = interval;
    const position = x => (x + 10) / 11 * 100;
    const signed = x => (x < 0 ? '−' : '+') + Math.abs(x);
    return `<figure class="ps-plot"><figcaption>${text(label)}</figcaption>
      <div class="ps-scale">
        <span class="ps-interval" style="left:${position(lo)}%;width:${position(hi)-position(lo)}%"></span>
        ${values.map(([name, value]) => `<span class="ps-point" style="left:${position(value)}%">${text(name)}<b>${signed(value)}</b></span>`).join('')}
      </div><div class="ps-range">MRI 95% CI &nbsp; ${signed(lo)} to ${signed(hi)}</div></figure>`;
  }

  function evidence(g) {
    const para = str => str ? `<p>${text(str)}</p>` : '';
    const item = x => `<div class="ps-item"><h4>${text(x.name)}</h4>${para(x.text)}${x.table ? table(x.table) : ''}${citations(x.refs)}</div>`;
    const route = ([name, ...steps]) => `<div class="ps-route"><b>${text(name)}</b>${steps.map(s => `<span>${text(s)}</span>`).join('')}</div>`;
    return `<div class="ps-detail ps-${g.id}">
      ${label(g)}<h3 id="ps-detail-title">${text(g.title)}</h3>${para(g.intro)}
      ${g.formula ? `<div class="ps-formula">${text(g.formula)}</div>` : ''}
      ${g.plot ? oxygenPlot(g.plot) + para(g.note) : ''}
      ${(g.routes || []).map(route).join('')}
      ${(g.items || []).map(item).join('')}
      ${g.table ? table(g.table) : ''}
      ${!g.plot ? para(g.note) : ''}${(g.afterTable || []).map(item).join('')}${para(g.foot)}
      ${g.next ? link(byId[g.next[0]], g.next[1]) : ''}
      ${citations(g.refs)}
    </div>`;
  }

  // Keep supporting evidence local to the selected block or measurement.
  document.addEventListener('click', e => {
    const button = e.target.closest('[data-study]');
    if (!button) return;
    document.getElementById('ps-detail-body').innerHTML = evidence(byId[button.dataset.study]);
    if (!dialog.open) dialog.showModal();
    else dialog.querySelector('button').focus({preventScroll: true});
    dialog.scrollTop = 0;
  });

  const related = k => groups.filter(g => g.blocks?.[k]);
  document.getElementById('bk-posture').innerHTML = '<span>Posture studies</span>' +
    groups.filter(g => g.blocks).map(g => link(g, g.label)).join('');
  function annotate(node) {
    const k = node.dataset.k, matches = related(k).filter(g => g.id !== 'ruled');
    if (!matches.length || !node.querySelector('.nt')) return;
    const {x, y, width} = node.querySelector('rect').getBBox();
    const title = matches.map(g => `${g.label} · ${g.blocks[k]}`).join(', ');
    node.setAttribute('aria-label', node.querySelector('.nt').textContent + '. Related posture study. ' + title);
    node.insertAdjacentHTML('beforeend', `<title>Posture study · ${text(title)}</title>` +
      matches.map((g, i) => `<g class="ps-marker ps-${g.id}" transform="translate(${x+width-18-25*i} ${y-10})">
        <circle cx="10" cy="10" r="12"/>${symbols[g.id]}</g>`).join(''));
  }
  function cardLinks(k) {
    const links = related(k).map(g => link(g, g.label + ' · ' + g.blocks[k]));
    return links.length ? `<div class="ps-links"><span>Posture study</span>${links.join('')}</div>` : '';
  }
  function paper(key, full = false) {
    const [title, url, short = title] = sources[key];
    return `<a class="ps-paper" href="${url}" target="_blank" rel="noopener">${text(full ? title : short)}</a>`;
  }
  function cite(sentence) {
    return text(sentence).replace(/\[(\w+)\]/g, (_, key) => paper(key));
  }

  function studyName(study) {
    return study.studies ? 'Multiple studies' : paper(study.source);
  }
  function inlineSource(study) {
    if (study.source === 'humphries') return '';
    return `<small class="ps-inline-source">${studyName(study)} <span>${text(study.method)}</span></small>`;
  }
  function sourceCell(study, span = 1) {
    if (!span) return '';
    if (study.source === 'humphries') return `<td class="ps-source" rowspan="${span}">Flow MRI</td>`;
    return `<td class="ps-source" rowspan="${span}">${studyName(study)} <small>${text(study.method)}</small></td>`;
  }
  function bindParameterHelp(box, hideOther) {
    const button = box.querySelector('button');
    const panel = box.querySelector('[role="tooltip"]');
    let pinned = false;
    function open() {
      if (!panel.hidden) return;
      hideOther();
      panel.hidden = false;
      button.setAttribute('aria-expanded', 'true');
      // Keep all labels accessible when moving between parameters.
      const table = box.closest('table').getBoundingClientRect();
      const tour = box.closest('#ps-tour');
      const bounds = getComputedStyle(tour).overflowY === 'visible'
        ? {top: 0, bottom: innerHeight} : tour.getBoundingClientRect();
      const above = table.top - Math.max(0, bounds.top);
      const below = Math.min(innerHeight, bounds.bottom) - table.bottom;
      panel.classList.toggle('below', above < panel.offsetHeight && below > above);
    }
    function hide() {
      if (panel.hidden) return false;
      pinned = false;
      panel.hidden = true;
      button.setAttribute('aria-expanded', 'false');
      return true;
    }
    box.addEventListener('pointerenter', e => { if (e.pointerType !== 'touch') open(); });
    box.addEventListener('pointerleave', e => {
      if (e.pointerType !== 'touch' && !pinned && !button.matches(':focus-visible')) hide();
    });
    button.addEventListener('blur', hide);
    button.addEventListener('focus', () => { if (button.matches(':focus-visible')) open(); });
    button.addEventListener('click', () => {
      if (pinned) return hide();
      pinned = true;
      open();
    });
    return hide;
  }
  function reading(value, unit) {
    if (unit) return (value < 0 ? '−' : '+') + Math.abs(value).toFixed(1) + ' ' + unit;
    return String(value);
  }
  function flowRows(step) {
    const side = step.rates === 'lateral' ? 0 : 1;
    const flowValue = pair => side ? `${pair[1].toFixed(2)} <small>(${signed(delta(pair))})</small>` : pair[0].toFixed(2);
    return step.metrics.map(id => {
      const m = flows[id];
      const use = m.used[side] ? 'Fit' : 'Check';
      const original = trial.before[id] === null
        ? '<span aria-label="Not modeled separately">/</span>' : trial.before[id].toFixed(2);
      const comparison = side
        ? `<td class="ps-model">${m.model[0].toFixed(2)}</td><td>${flowValue(m.study)}</td>`
        : `<td>${original}</td>`;
      return `<tr><th scope="row">${text(m.name)}<small class="ps-inline-source">${use}</small></th>
        <td>${m.study[0].toFixed(2)}</td>${comparison}
        <td class="ps-model">${flowValue(m.model)}</td><td class="ps-source">${use}</td></tr>`;
    }).join('');
  }
  function measureRows(step) {
    if (step.trial) return flowRows(step);
    const rows = step.metrics.map(id => metricFor(id, step.rates));
    return rows.map((m, i) => {
      // Neighboring measurements with the same protocol share one citation.
      const sameStudy = row => row?.source === m.source && row.method === m.method;
      let span = 0;
      if (!sameStudy(rows[i-1])) {
        while (sameStudy(rows[i+span])) span++;
      }
      return `<tr><th scope="row">${text(m.name)}${inlineSource(m)}</th><td class="ps-model">${text(modelReading(m))}</td>
        <td>${text(reading(m.measured, m.unit))}</td>${sourceCell(m, span)}</tr>`;
    }).join('');
  }
  function observations({title, source, note, table: values}) {
    return `<section class="ps-observations" aria-labelledby="ps-observed-title">
      <div><strong id="ps-observed-title">${text(title)}</strong> ${paper(source, true)}</div>
      ${table(values)}
      <p>${text(note)}</p>
    </section>`;
  }
  function showResults(step) {
    const run = step.rates;
    const paired = step.trial && run !== 'lateral';
    const headers = step.trial
      ? ['Flow · L/min', 'Literature', 'Original model', 'Fitted model', 'Use']
      : ['Δ from left lateral', run === 'extra' ? 'Earlier refit · 30 min' : 'Earlier model · 30 min', 'Measured', 'Study & method'];
    const heading = paired
      ? `<tr><th scope="col" rowspan="2">Flow · L/min</th>
          <th scope="colgroup" colspan="2">Left lateral</th>
          <th scope="colgroup" colspan="2">Supine <small>(Δ from left)</small></th>
          <th scope="col" rowspan="2">Supine use</th></tr>
        <tr><th scope="col">Literature</th><th scope="col">Model</th>
          <th scope="col">Literature</th><th scope="col">Model</th></tr>`
      : `<tr>${headers.map(h => `<th scope="col">${text(h)}</th>`).join('')}</tr>`;
    document.getElementById('ps-rates').innerHTML = `<table class="${step.trial ? 'ps-trial' : ''}${paired ? ' ps-paired' : ''}" aria-label="${text(step.title)}. Model and study comparison">
      <thead>${heading}</thead>
      <tbody class="ps-measures">${measureRows(step)}</tbody></table>
      ${step.observations ? observations(step.observations) : ''}`;
  }
  function tour(onStep) {
    const diagram = document.getElementById('diagram');
    const panel = document.getElementById('ps-tour');
    const toggle = document.getElementById('ps-toggle');
    const next = document.getElementById('ps-next');
    const back = document.getElementById('ps-back');
    const rail = panel.querySelector('.ps-rail');
    const sourceMenu = document.getElementById('ps-sources');
    function showSources(step) {
      const studies = step.trial ? flowStudies.filter(([key]) => key === 'humphries') : flowStudies;
      sourceMenu.querySelector('div').innerHTML = studies.map(([key, title, use]) =>
        `<p><a class="ps-paper" href="${sources[key][1]}" target="_blank" rel="noopener">${text(title)} ↗</a>${text(use)}</p>`
      ).join('') + '<a class="ps-paper" href="posture_check.html" target="_blank" rel="noopener">Full flow comparison ↗</a>';
    }
    document.addEventListener('pointerdown', e => {
      if (!sourceMenu.contains(e.target)) sourceMenu.open = false;
    });
    sourceMenu.addEventListener('focusout', e => {
      if (e.relatedTarget && !sourceMenu.contains(e.relatedTarget)) sourceMenu.open = false;
    });
    let index = 0;
    let popovers = [];
    const popoverSelector = '.ps-param';
    function hidePopovers(except = null) {
      return popovers.some(p => p.box !== except && p.hide());
    }
    document.addEventListener('pointerdown', e => {
      hidePopovers(e.target.closest(popoverSelector));
    });
    window.addEventListener('resize', () => hidePopovers());
    rail.innerHTML = steps.map((s, i) =>
      `<button type="button" aria-label="${i+1}. ${text(s.title)}">${i+1}</button>`).join('');

    const tabs = Array.from(panel.querySelectorAll('.ps-views button'));
    const views = tabs.map(b => document.getElementById(b.getAttribute('aria-controls')));
    const letters = 'ABC';
    let details = false;

    function readout([site, state, key], i, input) {
      const m = metrics[key];
      const name = input ? labels[site].name : (m.measuredName || m.name);
      const prefix = input ? '<small>Input</small> ' : '';
      const value = input ? m.model : reading(m.measured, m.unit);
      return `<div class="ps-readout ps-${state}"><span class="ps-letter">${letters[i]}</span>
        <span>${text(name)}</span><b>${prefix}${text(value)}</b></div>`;
    }
    function references(highlights) {
      const studies = new Map();
      highlights.forEach(([, , id], i) => {
        const key = metrics[id].source;
        if (key === 'humphries') return;
        if (!studies.has(key)) studies.set(key, []);
        studies.get(key).push(letters[i]);
      });
      return `<div class="ps-papers">${Array.from(studies, ([key, ids]) =>
        ids.length === highlights.length ? paper(key, true) : `<span>${ids.join(' · ')} ${paper(key)}</span>`).join('')}</div>`;
    }
    const percent = n => (100 * n).toFixed(1) + '%';
    const output = flows.qco_m.study[0];
    function parameterLabel(key, name, help) {
      return `<div class="ps-param">
        <button type="button" aria-controls="ps-help-${key}" aria-describedby="ps-help-${key}" aria-expanded="false">${text(name)}</button>
        <div id="ps-help-${key}" role="tooltip" hidden>${help}</div>
      </div>`;
    }
    function parameterTable(detail, prose) {
      const rows = Object.entries(detail.settings).map(([key, param]) => {
        const weight = Object.hasOwn(trial.weights, key);
        const fmt = n => weight ? percent(n) : '×' + n.toFixed(2);
        const name = weight ? param.name + ' weight' : param.name;
        const fitted = weight ? trial.weights[key] : trial.settings[key];
        const help = prose(param.help);
        const startFlow = param.flow ? flows[param.flow].study[0] : trial.initial[key] * output;
        const calculation = param.calculation ? `<strong>${prose(param.calculation)}</strong>` : '';
        const example = weight ? `<strong>Starting weight · flow ÷ cardiac output</strong>${startFlow.toFixed(2)} ÷ ${output.toFixed(2)} = ${percent(trial.initial[key])}
          <strong>Fitted weight · ${fmt(fitted)}</strong>We use this weight to calculate vessel resistance.` : '';
        return `<tr><th scope="row">${parameterLabel(key, name, help + calculation + example)}</th>
          <td aria-label="Absent before the posture model">/</td><td>${fmt(fitted)}</td></tr>`;
      });
      return `<table class="ps-results" aria-label="Left lateral parameter changes">
        <thead><tr><th scope="col">Parameter</th><th scope="col">Ours</th><th scope="col">Fitted</th></tr></thead>
        <tbody>${rows.join('')}</tbody></table>`;
    }

    function checkPlot(ids) {
      // Bar length compares the size of each change on one scale, in L/min.
      const limit = Math.max(...ids.flatMap(id => [flows[id].study, flows[id].model].map(a => Math.abs(delta(a)))));
      return `<figure class="ps-deltas"><figcaption>Change from left lateral · L/min</figcaption>${ids.map(id => {
        const row = flows[id];
        const bar = (label, pair, cls) => {
          const value = delta(pair);
          return `<div class="${cls}">${label}<i style="width:${100 * Math.abs(value) / limit}%" aria-hidden="true"></i><b>${signed(value)}</b></div>`;
        };
        return `<strong>${text(row.name)}</strong>${bar('Study', row.study, 'ps-study-bar')}${bar('Model', row.model, 'ps-model-bar')}`;
      }).join('')}</figure>`;
    }

    function flowCalculation({calculation, parameters}) {
      const {positions, azygosResistance} = trial.flowChecks;
      const pair = key => positions.map(p => p[key]);
      const fmt = (n, digits = 2) => n.toFixed(digits);
      const table = (title, body, heading = 'Model') => `<table class="ps-results ps-calc" aria-label="${title}">
        <thead><tr><th scope="col">${heading}</th><th scope="col">Left lateral</th><th scope="col">Supine</th></tr></thead>
        <tbody>${body}</tbody></table>`;
      const row = (label, unit, values, digits = 2, result = false) =>
        `<tr${result ? ' class="ps-total"' : ''}><th scope="row">${label} <small>${unit}</small></th>
          ${values.map(v => `<td>${fmt(v, digits)}</td>`).join('')}</tr>`;
      const equation = (expression, value, rule = '', unit = ' L/min') =>
        `<tr class="ps-equation"><td colspan="3">${rule ? `<div>${rule}</div>` : ''}${expression} ≈ <strong>${fmt(value)}${unit}</strong></td></tr>`;
      if (parameters) {
        return Object.entries(parameters).map(([key, segment]) => {
          const {symbol, name, flow, from, to, help} = segment;
          const drop = positions.map(p => p[from] - p[to]);
          const {study, model} = flows[flow];
          // Check the fitted multiplier from the solved pressure drops and flows.
          const r = drop.map((dp, i) => dp / model[i]);
          return table(`${name} resistance multiplier`,
            row('Measured flow', 'L/min', study) +
            row('Model ΔP', 'mmHg', drop, 5) +
            row('R = ΔP ÷ flow', 'mmHg·min/L', r, 4, true) +
            equation(`${symbol} = ${fmt(r[1], 4)} ÷ ${fmt(r[0], 4)}`, trial.settings[key], '', ''),
            parameterLabel(key, `${symbol} · ${name}`, text(help)));
        }).join('');
      }
      if (calculation === 'azygos') {
        const drop = positions.map(p => p.lower - p.central);
        const flow = flows.q_az.model;
        return table('Azygos flow from venous pressures and resistance',
          row('Lower veins', 'mmHg', pair('lower'), 3) +
          row('Central veins', 'mmHg', pair('central'), 3) +
          row('Pressure drop', 'mmHg', drop, 3) +
          row('Resistance', 'mmHg·min/L', positions.map(() => azygosResistance), 3) +
          row('Azygos flow', 'L/min', flow, 2, true) +
          equation(`${fmt(flow[0])} × (${fmt(drop[1], 3)} ÷ ${fmt(drop[0], 3)})`, flow[1],
                   'Flow = pressure drop ÷ resistance'));
      }
      const sv = flows.sv_m.model;
      const hr = [trial.heartRates.lateral[0], trial.heartRates.base[0]];
      const back = positions[1];
      const drop = positions.map(p => p.arterial - p.lower);
      return table('Cardiac output and flow at the aortic bifurcation',
        row('Stroke volume', 'mL', sv) +
        row('MHR', 'bpm', hr) +
        row('Cardiac output', 'L/min', flows.qco_m.model, 2, true) +
        equation(`${fmt(sv[1])} × ${fmt(hr[1])} ÷ 1,000`, flows.qco_m.model[1]) +
        row('Arterial − venous', 'mmHg', drop) +
        row('Legs & pelvis', 'L/min', pair('legs')) +
        row('Uterus', 'L/min', pair('uterus')) +
        row('Aortic bifurcation', 'L/min', flows.q_bif.model, 2, true) +
        equation(`${fmt(back.legs)} + ${fmt(back.uterus)}`, flows.q_bif.model[1])) +
        `<details class="ps-branches"><summary>Pressure and resistance</summary>
          ${table('Driving pressure and effective branch resistance',
            row('Arteries', 'mmHg', pair('arterial')) +
            row('Lower veins', 'mmHg', pair('lower')) +
            row('Pressure drop', 'mmHg', drop) +
            row('Legs & pelvis', 'mmHg·min/L', pair('legResistance')) +
            equation(`${fmt(drop[1])} ÷ ${fmt(back.legResistance)}`, back.legs,
                     `Arterial resistance varies with pressure (${paper('carsonResistance')}).`) +
            row('Uterus', 'mmHg·min/L', pair('uterineResistance')) +
            equation(`${fmt(drop[1])} ÷ ${fmt(back.uterineResistance)}`, back.uterus))}
        </details>`;
    }

    function detailContent({detail, rates}) {
      const prose = s => cite(s.replace(/\{(\w+)(?:\.(\w+))?\}/g, (_, id, field) => {
        if (id === 'gradient') return trial.gradient;
        if (id === 'ivcStart') return trial.flowChecks.ivcStart;
        if (id === 'uterineK') return trial.settings.X_RUT_SUP.toFixed(2);
        if (id === 'gain') return trial.settings.X_BR_GHR.toFixed(2);
        if (id === 'baseR') return trial.baseResistance.toFixed(2);
        if (id === 'scale') return trial.settings.X_RSYS.toFixed(2);
        if (id === 'scaledR') return (trial.baseResistance * trial.settings.X_RSYS).toFixed(2);
        if (id === 'bypass') return (trial.initial.other * output).toFixed(2);
        if (flows[id]) {
          const {study, model} = flows[id];
          return {left: study[0], model: model[1], study: study[1], gap: Math.abs(model[1]-study[1])}[field].toFixed(2);
        }
        const row = metricFor(id, rates);
        return reading(field === 'model' ? row.model : row.measured, row.unit);
      }));
      let rows = '';
      if (detail.settings) {
        rows = parameterTable(detail, prose);
      } else if (detail.parameters || detail.calculation) {
        rows = flowCalculation(detail);
      } else if (detail.inputs) {
        rows = `<div class="ps-numbers">${detail.inputs.map((row, i) => readout(row, i, true)).join('')}</div>`;
      }
      if (detail.method) {
        rows += `<details class="ps-branches"><summary>Fit method and assumptions</summary>
          ${detail.method.map(line => `<p>${prose(line)}</p>`).join('')}</details>`;
      }
      return `<p>${prose(detail.description)}</p>${rows}`;
    }
    function measurements(step) {
      const readouts = step.detail.calculation ? checkPlot(step.metrics) : step.trial ? '' : `<div class="ps-numbers">${step.highlights.map((row, i) =>
        readout(row, i, false)).join('')}</div>${references(step.highlights)}`;
      return `<p>${cite(step.description)}</p>${readouts}
        ${step.finding ? `<p>${cite(step.finding)}</p>` : ''}${step.more ? link(byId[step.more[0]], step.more[1]) : ''}`;
    }
    // Switching tabs keeps the animation, flow table and step controls in place.
    function selectView(tab) {
      hidePopovers();
      details = tab === tabs[1];
      tabs.forEach((b, i) => {
        b.setAttribute('aria-selected', String(b === tab));
        b.tabIndex = b === tab ? 0 : -1;
        views[i].setAttribute('aria-hidden', String(b !== tab));
      });
      drawLabels();
    }
    tabs.forEach((button, i) => {
      button.addEventListener('click', () => selectView(button));
      button.addEventListener('keydown', e => {
        const target = {ArrowRight: 1 - i, ArrowLeft: 1 - i, Home: 0, End: 1}[e.key];
        if (target === undefined) return;
        e.preventDefault();
        tabs[target].focus();
        selectView(tabs[target]);
      });
    });
    function show(n) {
      index = n;
      const step = steps[n];
      panel.hidden = false;
      sourceMenu.open = false;
      sourceMenu.hidden = step.phase === 'oxygen';
      showSources(step);
      toggle.setAttribute('aria-expanded', 'true');
      diagram.dataset.posture = step.phase;
      showResults(step);
      Array.from(rail.children).forEach((b, i) => b.setAttribute('aria-current', i === n ? 'step' : 'false'));
      tabs[1].textContent = step.detail.calculation ? 'How we calculate' : 'How we fit';
      views[0].innerHTML = measurements(step);
      views[1].innerHTML = detailContent(step);
      popovers = Array.from(diagram.querySelectorAll(popoverSelector), box => ({
        box, hide: bindParameterHelp(box, () => hidePopovers(box))
      }));
      selectView(tabs[step.detail.settings ? 1 : 0]);
      back.disabled = n === 0;
      next.textContent = n === steps.length - 1 ? 'Done' : 'Next';
      onStep(step.phase);
    }
    function baselineLabels(sites) {
      const tags = Object.entries(sites).map(([key, {name, site: [x, y], at: [tx, ty], centered}]) => {
        const resistance = key === 'X_RSYS';
        const value = resistance ? 'Resistance multiplier' : 'Fitted flow weight';
        const end = centered ? [tx, ty + 9] : [tx - 6, ty + 7];
        return `<g class="${resistance ? 'ps-resistance' : 'ps-weight'}">
          <title>${text(key)} · ${text(name)} · ${text(value)}</title>
          <path d="M${x} ${y} L${end.join(' ')}"/><circle cx="${x}" cy="${y}" r="3.6"/>
          <text x="${tx}" y="${ty}" text-anchor="${centered ? 'middle' : 'start'}">${text(resistance ? 'Systemic arteries' : name)}</text></g>`;
      });
      // The ovarian/lumbar route bypasses only the lower IVC segment.
      return `<g class="ps-baseline-fit">
        <path class="ps-ov-path" d="M60 457 C-3 457 -3 420 60 420"/>
        <text x="125" y="144">Fitted parameters
          <tspan class="ps-weight" x="125" dy="16">4 flow weights</tspan><tspan class="ps-resistance" x="125" dy="15">1 multiplier</tspan></text>
        ${tags.join('')}</g>`;
    }
    function fitLabels(parameters) {
      const resistance = (key, site, y) => {
        const {symbol, name} = parameters[key];
        return `<g transform="translate(41 ${y})"><title>${text(name)}</title>
          <text class="ps-site" text-anchor="end" y="-13">${text(labels[site].name)}</text>
          <text text-anchor="end">${text(symbol)} <tspan>resistance</tspan></text></g>`;
      };
      return `<g class="ps-ivc-fit">${resistance('X_K2', 'renal', 381)}${resistance('X_K1', 'origin', 464)}</g>`;
    }
    function drawLabels() {
      if (panel.hidden) return;
      const layer = document.getElementById('ps-labels');
      const step = steps[index];
      if (details && step.detail.settings) {
        layer.innerHTML = baselineLabels(step.detail.settings);
        return;
      }
      if (details && step.detail.parameters) {
        layer.innerHTML = fitLabels(step.detail.parameters);
        return;
      }
      const highlights = (details && step.detail.inputs) || step.highlights;
      layer.innerHTML = highlights.map(([id, state], i) => {
        const {at: [x, y], short, name, left} = labels[id];
        const title = left ? `<text x="-15" text-anchor="end" class="ps-site">${text(name)}</text>`
          : `<text x="15">${text(short || name)}</text>`;
        return `<g transform="translate(${x} ${y})" class="ps-${state}"><title>${text(name)}</title>
          <circle class="cue" r="10"/>${step.trial ? '<circle r="5"/>' : `<circle r="10"/><text class="letter">${letters[i]}</text>`}${title}</g>`;
      }).join('');
    }
    function close() {
      if (panel.hidden) return;
      hidePopovers();
      panel.hidden = true;
      delete diagram.dataset.posture;
      toggle.setAttribute('aria-expanded', 'false');
      onStep(null);
    }
    function dismiss() {
      close();
      toggle.focus({preventScroll: true});
    }
    document.getElementById('ps-close').addEventListener('click', dismiss);
    document.addEventListener('keydown', e => {
      if (panel.hidden || dialog.open || e.key !== 'Escape') return;
      if (sourceMenu.open) {
        sourceMenu.open = false;
        sourceMenu.querySelector('summary').focus({preventScroll: true});
        e.preventDefault();
        e.stopImmediatePropagation();
      } else if (hidePopovers()) {
        e.preventDefault();
        e.stopImmediatePropagation();
      } else dismiss();
    });
    rail.addEventListener('click', e => {
      const i = Array.from(rail.children).indexOf(e.target);
      if (i >= 0) show(i);
    });
    back.addEventListener('click', () => show(index - 1));
    next.addEventListener('click', () => index === steps.length - 1 ? dismiss() : show(index + 1));
    document.getElementById('ps-replay').addEventListener('click', () => onStep(steps[index].phase, true));
    function pulseRates() {
      return panel.hidden ? trial.heartRates.lateral : ratesFor(steps[index])[steps[index].rates];
    }
    function open() { show(0); }
    return {open, close, drawLabels, pulseRates};
  }

  // Convert simulated L/min to dimensionless ratios for the moving dots.
  const signals = {origin: 'q_orig', renal: 'q_ivc', azygos: 'q_az', aorta: 'q_bif'};
  function flowChange(id) {
    if (id === 'uterus') return trial.uterineChange;
    const pair = flows[signals[id]].model;
    return delta(pair) / pair[0];
  }
  return {annotate, cardLinks, flowChange, tour, sourceUrl: key => sources[key]?.[1]};
})();
