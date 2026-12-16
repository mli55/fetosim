/* Posture is a separate study. Only the links depend on the contraction blocks in view.
   The evidence, diagram marks and deceleration rows all use scope.json. */
const postureScope = (function () {
  "use strict";
  const {groups, sources, decelerations, steps, labels, heartRates, metrics} = JSON.parse(document.getElementById('bk-scope').textContent);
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
    const values = [['Model', oxygen.extra.model], ['Limit', limit], ['MRI', oxygen.measured]];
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

  document.getElementById('decel').innerHTML =
    '<div class="dc-h"><span>Cause</span><span>Deceleration</span><span>Timing</span><span>Contraction pathway</span></div>' +
    decelerations.map(({cause, type, timing, role, part}) => {
      const tag = part ? 'button' : 'div';
      const attrs = part ? `type="button" data-part="${part}"` : '';
      return `<${tag} class="dc" ${attrs}>${[cause, type, timing, role].map(v => `<span>${text(v)}</span>`).join('')}</${tag}>`;
    }).join('');

  const related = k => groups.filter(g => g.blocks?.[k]);
  document.getElementById('bk-posture').innerHTML = '<span>Related posture evidence</span>' +
    groups.filter(g => g.blocks).map(g => link(g, g.label)).join('');
  function annotate(node) {
    const k = node.dataset.k, matches = related(k);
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
  const {lateral, base, measured: heartStudies} = heartRates;
  const heartViews = [['maternal-heart', '16 236 128 128'], ['fheart', '820 286 64 64']];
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
    return `<small class="ps-inline-source">${studyName(study)} <span>${text(study.method)}</span></small>`;
  }
  function sourceCell(study, span = 1) {
    if (!span) return '';
    return `<td class="ps-source" rowspan="${span}">${studyName(study)} <small>${text(study.method)}</small></td>`;
  }
  function sourceDetails(study) {
    // Use the same study records as the printable Data limits table.
    const studies = byId[study.studies].table.studies;
    const changes = studies.map(([, value]) => value).filter(v => v.endsWith(' bpm')).map(v => v.slice(0, -4));
    const rows = studies.map(([key, value, method]) =>
      `<div>${paper(key)}<b>${text(value)}</b><p>${text(method)}</p></div>`).join('');
    return `<div class="ps-studies">
      <button type="button" aria-controls="ps-evidence" aria-expanded="false">${text(changes.join(' / '))}
        <span>${mark('data')}${text(study.limits)}</span></button>
      <div id="ps-evidence" role="region" aria-label="Maternal heart rate studies" hidden>${rows}</div>
    </div>`;
  }
  function mhrComparison(value) {
    return `<div class="ps-mhr">
      <button type="button" class="ps-trace-btn" aria-controls="ps-mhr-chart" aria-expanded="false">
        <svg aria-hidden="true" viewBox="0 0 20 16"><path d="M1 13H4Q6 13 7 4T10 5Q11 9 15 9H19"/></svg>
        ${value}<span class="ps-sr">Compare maternal heart rate curves</span>
      </button>
      <div id="ps-mhr-chart" role="region" aria-label="Maternal heart rate comparison" hidden>
        <div class="ps-chart-head"><strong>Modeled MHR · bpm</strong>
          <div class="seg" role="group" aria-label="Time range">
            <button type="button" aria-pressed="true">30 min</button>
            <button type="button" aria-pressed="false">First 2 min</button>
          </div>
        </div>
        <svg class="ps-plot-mhr" role="slider" tabindex="0" aria-label="Inspect maternal heart rate by time" aria-valuemin="0"></svg>
        <div class="ps-chart-values"></div>
        <p>Turn at 10–20 s · No contractions · End avg = final 60 s</p>
        <p><a href="mhr.html">Compare MHR during contractions →</a></p>
      </div>
    </div>`;
  }

  function bindMhr(panel) {
    const trace = heartRates.mhrTrace;
    const svg = panel.querySelector('svg');
    const ranges = panel.querySelectorAll('.seg button');
    const series = [
      ['lateral', 'Left lateral', 'var(--muted)'],
      ['base', 'Supine · Base', 'var(--accent)'],
      ['extra', 'Supine · Refit', 'var(--c3)']
    ];
    const sample = (key, i) => trace[key][Math.min(i, trace[key].length - 1)];
    const last = trace.seconds / trace.interval;
    const count = 60 / trace.interval;
    const initial = trace.base.indexOf(Math.max(...trace.base));
    const summary = panel.querySelector('.ps-chart-values');
    summary.innerHTML = '<span>Position</span><b></b><span>Peak</span><span>End avg</span>' +
      series.map(([key, label, color]) => {
        let sum = 0;
        for (let i = last - count + 1; i <= last; i++) sum += sample(key, i);
        return `<span style="color:${color}">${label}</span><b style="color:${color}"></b>
          <span>${Math.max(...trace[key]).toFixed(2)}</span><span>${(sum / count).toFixed(2)}</span>`;
      }).join('');
    const readings = summary.querySelectorAll('b');
    let limit = last, left = 25, right;
    const x = i => left + (right - left) * i / limit;
    const y = v => 125 - 30 * (v - 80);
    let index = initial;
    function inspect(i) {
      index = i;
      const sec = i * trace.interval;
      readings[0].textContent = Math.floor(sec / 60) + ':' + String(Math.floor(sec % 60)).padStart(2, '0') + (sec % 1 ? '.5' : '');
      svg.setAttribute('aria-valuenow', sec);
      svg.setAttribute('aria-valuetext', readings[0].textContent + ', ' +
        series.map(([key, label]) => label + ' ' + sample(key, i).toFixed(2) + ' bpm').join(', '));
      svg.querySelector('g').setAttribute('transform', `translate(${x(i)},0)`);
      const dots = svg.querySelectorAll('circle');
      series.forEach(([key], j) => {
        const v = sample(key, i);
        dots[j].setAttribute('cy', y(v));
        readings[j + 1].textContent = v.toFixed(2);
      });
    }
    function draw() {
      svg.setAttribute('aria-valuemax', limit * trace.interval);
      right = svg.clientWidth - 16;
      const zoom = limit !== last;
      const [from, to] = trace.turn.map(t => x(t / trace.interval));
      const ticks = zoom ? [0, 30, 60, 90, 120] : [0, 5, 10, 15, 20, 25, 30];
      const axis = ticks.map(t => `<text x="${x(t * (zoom ? 1 : 60) / trace.interval)}" y="149" text-anchor="middle">${t}${zoom ? 's' : 'm'}</text>`).join('');
      const grid = [80, 81, 82, 83].map(v =>
        `<text x="0" y="${y(v)+4}">${v}</text><path stroke="var(--line)" d="M${left} ${y(v)}H${right}"/>`).join('');
      const curves = series.map(([key,,color]) => {
        const points = trace[key].slice(0, limit+1).map((v,i) => x(i).toFixed(2) + ',' + y(v).toFixed(2));
        if (points.length <= limit) points.push(right + ',' + y(sample(key, limit)));
        return `<polyline points="${points.join(' ')}" fill="none" stroke="${color}" stroke-width="2" stroke-linejoin="round" ${key === 'lateral' ? 'stroke-dasharray="4 3"' : ''}/>`;
      }).join('');
      const dots = series.map(([,,color]) => `<circle r="3" fill="${color}"/>`).join('');
      svg.innerHTML = `<rect x="${from}" y="10" width="${to-from}" height="123" fill="var(--stage)"/>
        ${grid}${axis}${curves}<g><path stroke="var(--muted)" opacity=".6" d="M0 10V133"/>${dots}</g>`;
      inspect(initial);
    }
    ranges.forEach((button, i) => button.onclick = () => {
      limit = i ? 120 / trace.interval : last;
      ranges.forEach(b => b.setAttribute('aria-pressed', String(b === button)));
      draw();
    });
    svg.onkeydown = e => {
      const actions = {ArrowLeft: index-1, ArrowRight: index+1, ArrowDown: index-1, ArrowUp: index+1,
        PageUp: index+60, PageDown: index-60, Home: 0, End: limit};
      if (Object.hasOwn(actions, e.key)) {
        e.preventDefault();
        e.stopPropagation();
        inspect(Math.max(0, Math.min(limit, actions[e.key])));
      }
    };
    svg.onpointermove = svg.onpointerdown = e => {
      const f = (e.clientX - svg.getBoundingClientRect().left - left) / (right - left);
      inspect(Math.round(limit * Math.max(0, Math.min(1, f))));
    };
    svg.onpointerleave = e => { if (e.pointerType === 'mouse') inspect(initial); };
    return draw;
  }

  function bindPopover(box, hideOther) {
    const button = box.querySelector('button');
    const panel = box.querySelector('[role="region"]');
    const draw = panel.id === 'ps-mhr-chart' ? bindMhr(panel) : null;
    let pinned = false;
    function open() {
      if (!panel.hidden) return;
      hideOther();
      panel.hidden = false;
      panel.style.maxHeight = '';
      draw?.();
      button.setAttribute('aria-expanded', 'true');
      // Anchor to the result without moving the table, even on a narrow screen.
      const rect = button.getBoundingClientRect();
      const left = Math.min(innerWidth - panel.offsetWidth - 12, rect.left + (rect.width - panel.offsetWidth) / 2);
      panel.style.left = Math.max(12, left) - rect.left + 'px';
      const below = innerHeight - rect.bottom;
      const above = rect.top >= panel.scrollHeight + 12 || rect.top > below;
      panel.style.maxHeight = (above ? rect.top : below) - 12 + 'px';
      panel.classList.toggle('below', !above);
    }
    function hide() {
      pinned = false;
      panel.hidden = true;
      button.setAttribute('aria-expanded', 'false');
    }
    const target = draw ? box.closest('td') : box;
    const label = draw && target.previousElementSibling;
    const enter = e => { if (e.pointerType !== 'touch') open(); };
    target.addEventListener('pointerenter', enter);
    if (label) {
      label.addEventListener('pointerenter', enter);
      label.addEventListener('pointerleave', e => {
        if (!pinned && !target.contains(e.relatedTarget) && !box.matches(':focus-within')) hide();
      });
    }
    target.addEventListener('pointerleave', e => {
      if (e.pointerType !== 'touch' && !pinned && !box.matches(':focus-within')) hide();
    });
    box.addEventListener('focusout', e => { if (e.relatedTarget && !box.contains(e.relatedTarget)) hide(); });
    button.addEventListener('focus', () => { if (button.matches(':focus-visible')) open(); });
    button.addEventListener('click', () => {
      if (pinned) return hide();
      pinned = true;
      open();
    });
    return (restoreFocus = true) => {
      if (panel.hidden) return false;
      if (restoreFocus && panel.contains(document.activeElement)) button.focus({preventScroll: true});
      hide();
      return true;
    };
  }
  function reading(value, unit) {
    if (unit) return (value < 0 ? '−' : '+') + Math.abs(value).toFixed(1) + ' ' + unit;
    return String(value);
  }
  function measureRows(step) {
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
  function heartRows(run) {
    return heartStudies.map((study, i) => {
      const {name, abbr, delta} = study;
      const [id, view] = heartViews[i];
      const value = heartRates[run][i], d = value - lateral[i];
      const change = (d > 0 ? '+' : '') + d.toFixed(1).replace('-', '−');
      const icon = `<svg aria-hidden="true" viewBox="${view}"><use href="#${id}"/></svg>`;
      const label = `<th scope="row" aria-label="${name} heart rate (${abbr}) in bpm">
        <span>${icon}<span>${name} </span>${abbr} <small>bpm</small></span>
        ${run === 'lateral' ? '' : inlineSource(study)}</th>`;
      const reading = run === 'lateral' ? value.toFixed(1) : `${change} <small>(${value.toFixed(1)} bpm)</small>`;
      const model = `<td class="ps-model">${abbr === 'MHR' ? mhrComparison(reading) : reading}</td>`;
      if (run === 'lateral') {
        return `<tr>${label}${model}<td>Reference</td>
          <td class="ps-source">—</td></tr>`;
      }
      const observation = study.studies ? sourceDetails(study) : delta.split(' · ').map(s => `<span>${text(s)}</span>`).join(' ');
      return `<tr>${label}${model}
        <td>${observation}</td>${sourceCell(study)}</tr>`;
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
    const measure = run === 'lateral' ? 'Flow · L/min' : 'Δ from left lateral';
    const heading = {lateral:'Model', base:'Base model', extra:'Refit model'}[run];
    const time = run === 'lateral' ? '' : ' <small>· 30 min</small>';
    document.getElementById('ps-rates').innerHTML = `<table aria-label="${text(step.title)}. Model and study comparison">
      <thead><tr><th scope="col">${measure}</th><th scope="col">${heading}${time}</th>
      <th scope="col">Measured</th><th scope="col">Study &amp; method</th></tr></thead>
      <tbody class="ps-measures">${measureRows(step)}</tbody>
      <tbody class="ps-hearts" aria-label="Heart rates in beats per minute">${heartRows(run)}</tbody></table>
      ${step.observations ? observations(step.observations) : ''}`;
  }
  function tour(onStep) {
    const diagram = document.getElementById('diagram');
    const panel = document.getElementById('ps-tour');
    const toggle = document.getElementById('ps-toggle');
    const next = document.getElementById('ps-next');
    const back = document.getElementById('ps-back');
    const rail = panel.querySelector('.ps-rail');
    let index = 0;
    let popovers = [];
    function hidePopovers(except = null, restore = true) {
      return popovers.filter(p => p.box !== except).some(p => p.hide(restore));
    }
    document.addEventListener('pointerdown', e => {
      hidePopovers(e.target.closest('.ps-studies, .ps-mhr'), false);
    });
    window.addEventListener('resize', () => hidePopovers());
    rail.innerHTML = steps.map((s, i) =>
      `<button type="button" aria-label="${i+1}. ${text(s.title)}">${i+1}</button>`).join('');

    let fitting = false;
    const copy = panel.querySelector('.ps-copy');
    function readout([id, state, note, metric], i) {
      const row = metric && metricFor(metric, steps[index].rates);
      const value = row ? (note === 'MRI' ? row.measured : row.model) : '';
      return `<div class="ps-readout ps-${state}"><span class="ps-letter">${'ABC'[i]}</span>
        <span>${text(labels[id].name)}</span><b>${text(note)} ${text(value)}</b></div>`;
    }
    function content(step) {
      const source = step.source ? paper(step.source, true) : '';
      if (fitting) {
        const {parameters, note} = step.fit;
        const rows = Object.values(parameters).map(([symbol, name, value]) =>
          `<div class="ps-readout"><strong>${text(symbol)}</strong><span>${text(name)}</span><b>${text(value)}</b></div>`).join('');
        const [upper, lower] = step.metrics.map(id => metrics[id].measured);
        return `<p>We used least squares to fit both IVC flows (${text(upper)}, ${text(lower)}) and cardiac output (${text(metrics.output.measured)}).</p>
          <div class="ps-numbers ps-parameters">${rows}</div>${source}<p>${text(note)}</p>`;
      }
      return `<p>${cite(step.description)}</p>
        <div class="ps-numbers">${step.highlights.map(readout).join('')}</div>${source}
        ${step.finding ? `<p>${cite(step.finding)}</p>` : ''}${step.more ? link(byId[step.more[0]], step.more[1]) : ''}`;
    }
    // Switch the annotations without restarting the step or moving keyboard focus.
    copy.addEventListener('click', e => {
      const button = e.target.closest('[data-ivc-view]');
      if (!button || button.getAttribute('aria-pressed') === 'true') return;
      fitting = button.dataset.ivcView === 'fit';
      copy.querySelectorAll('[data-ivc-view]').forEach(b => b.setAttribute('aria-pressed', String(b === button)));
      copy.querySelector('.ps-step-body').innerHTML = content(steps[index]);
      drawLabels();
    });
    function show(n) {
      index = n;
      fitting = false;
      const step = steps[n];
      panel.hidden = false;
      toggle.setAttribute('aria-expanded', 'true');
      diagram.dataset.posture = step.phase;
      showResults(step);
      popovers = Array.from(diagram.querySelectorAll('.ps-studies, .ps-mhr'), box => ({
        box, hide: bindPopover(box, () => hidePopovers(box, false))
      }));
      Array.from(rail.children).forEach((b, i) => b.setAttribute('aria-current', i === n ? 'step' : 'false'));
      const views = step.fit ? `<div class="seg ps-ivc-views" role="group" aria-label="IVC measurements and model calibration">
        <button type="button" data-ivc-view="mri" aria-pressed="true">MRI measurements</button>
        <button type="button" data-ivc-view="fit" aria-pressed="false">How we fit</button>
      </div>` : '';
      copy.innerHTML = `<div class="ps-step-body">${content(step)}</div>${views}`;
      back.disabled = n === 0;
      next.textContent = n === steps.length - 1 ? 'Done' : 'Next';
      onStep(step.phase);
    }
    function fitLabels({K2, K1, g_vl}) {
      const resistance = ([symbol, name, value], site, y) =>
        `<g transform="translate(41 ${y})"><title>${text(name)}</title>
          <text class="ps-site" text-anchor="end" y="-13">${text(labels[site].name)}</text>
          <text text-anchor="end">${text(symbol)} <tspan>${text(value)}</tspan></text></g>`;
      // g_vl is a pressure difference across the venous return path, not a third stenosis.
      return `<g class="ps-ivc-fit">
        ${resistance(K2, 'renal', 381)}${resistance(K1, 'origin', 464)}
        <g transform="translate(148 411)"><title>${text(g_vl[1])}</title>
          <path d="M-76 -53 H-9 M-77 56 H-9" stroke-dasharray="2 3" opacity=".65"/>
          <path d="M-9 -53 H0 V56 H-9"/>
          <text class="ps-site" x="6" y="-19">Pressure drop</text>
          <text x="6" y="-6">${text(g_vl[0])}</text>
          <text x="6" y="8"><tspan>${text(g_vl[2])}</tspan></text>
        </g></g>`;
    }
    function drawLabels() {
      if (panel.hidden) return;
      const layer = document.getElementById('ps-labels');
      if (fitting) {
        layer.innerHTML = fitLabels(steps[index].fit.parameters);
        return;
      }
      layer.innerHTML = steps[index].highlights.map(([id, state], i) => {
        const {at: [x, y], short, name, left} = labels[id];
        const title = left ? `<text x="-15" text-anchor="end" class="ps-site">${text(name)}</text>`
          : `<text x="15">${text(short || name)}</text>`;
        return `<g transform="translate(${x} ${y})" class="ps-${state}"><title>${text(name)}</title>
          <circle class="cue" r="10"/><circle r="10"/><text class="letter">${'ABC'[i]}</text>${title}</g>`;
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
      if (hidePopovers()) {
        e.preventDefault();
        e.stopImmediatePropagation();
      } else if (!document.fullscreenElement) dismiss();
    });
    rail.addEventListener('click', e => {
      const i = Array.from(rail.children).indexOf(e.target);
      if (i >= 0) show(i);
    });
    back.addEventListener('click', () => show(index - 1));
    next.addEventListener('click', () => index === steps.length - 1 ? dismiss() : show(index + 1));
    document.getElementById('ps-replay').addEventListener('click', () => onStep(steps[index].phase, true));
    function pulseRates(squeeze) {
      if (!panel.hidden) return heartRates[steps[index].rates];
      // Between the two poses in the looping overview, ease the beat with the narrowing.
      return lateral.map((rate, i) => rate + squeeze * (base[i] - rate));
    }
    return {open: () => show(0), close, drawLabels, pulseRates};
  }

  // Read model endpoints from the same tables shown with the evidence.
  const change = value => parseFloat(value.replace('−', '-')) / 100;
  const flowChange = id => change(metrics[id].model);
  const extra = Object.fromEntries(['uterus', 'aorta', 'azygos'].map(id => [id, change(metrics[id].extra.model)]));
  return {annotate, cardLinks, flowChange, tour, extra};
})();
