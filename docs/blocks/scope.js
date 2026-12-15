/* Posture is a separate study. Only the links depend on the contraction blocks in view.
   The menu, evidence, diagram marks and deceleration rows all use scope.json. */
const postureScope = (function () {
  "use strict";
  const {groups, sources, decelerations, steps, labels, heartRates} = JSON.parse(document.getElementById('bk-scope').textContent);
  const map = document.getElementById('scope-map');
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
  const link = (g, name) => `<a class="ps-link" href="#scope-${g.id}">${mark(g.id)}${text(name)}</a>`;

  function citations(refs) {
    if (!refs) return '';
    return `<div class="ps-refs">${refs.map(ref => {
      const [key, detail] = Array.isArray(ref) ? ref : [ref];
      const [name, url] = sources[key];
      const title = text(name + (detail ? ' · ' + detail : ''));
      return url ? `<a href="${url}">${title}</a>` : `<span>${title}</span>`;
    }).join('')}</div>`;
  }

  function table({heading, rows}) {
    const cell = v => typeof v === 'string' ? '<td>' + text(v) + '</td>'
      : '<td class="ps-' + v.result + '">' + text(v.label) + '</td>';
    const row = ([key, ...values]) => `<tr><th scope="row">${text(key)}</th>${values.map(cell).join('')}</tr>`;
    return `<table><thead><tr>${heading.map(h => `<th scope="col">${text(h)}</th>`).join('')}</tr></thead>
      <tbody>${rows.map(row).join('')}</tbody></table>`;
  }

  function oxygenPlot({label, values, interval}) {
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
    const item = x => `<div class="ps-item"><h4>${text(x.name)}</h4>${para(x.text)}${citations(x.refs)}</div>`;
    const route = ([name, ...steps]) => `<div class="ps-route"><b>${text(name)}</b>${steps.map(s => `<span>${text(s)}</span>`).join('')}</div>`;
    return `<div id="scope-${g.id}" class="ps-detail ps-${g.id}" role="region" aria-labelledby="ps-btn-${g.id}">
      <h3>${text(g.title)}</h3>${para(g.intro)}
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

  map.style.setProperty('--rows', groups.length);
  map.innerHTML = groups.map(g => `<button type="button" class="ps-choice" id="ps-btn-${g.id}"
      aria-controls="scope-${g.id}" aria-expanded="false">
      ${label(g)}<span>${text(g.summary)}</span><span class="ps-chevron" aria-hidden="true"></span>
    </button>${evidence(g)}`).join('');

  const narrow = matchMedia('(max-width: 800px)');
  function show(id, jump) {
    for (const g of groups) {
      const button = document.getElementById('ps-btn-' + g.id);
      button.setAttribute('aria-expanded', String(g.id === id));
      if (jump && g.id === id) {
        button.focus({preventScroll: true});
        const target = narrow.matches ? button : document.getElementById('scope');
        target.scrollIntoView({block: 'start'});
      }
    }
  }
  map.querySelectorAll('.ps-choice').forEach(btn => btn.addEventListener('click', () => {
    const id = btn.getAttribute('aria-controls').slice(6);
    const collapse = narrow.matches && btn.getAttribute('aria-expanded') === 'true';
    show(collapse ? '' : id, narrow.matches);
  }));
  const fromHash = () => {
    const id = location.hash.slice(7);
    if (location.hash.startsWith('#scope-') && byId[id]) show(id, true);
  };
  // Handle a second click on the same fragment as well as browser history.
  document.addEventListener('click', async e => {
    const a = e.target.closest('.ps-link');
    if (!a || e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
    const hash = a.getAttribute('href');
    if (document.fullscreenElement) {
      e.preventDefault();
      await document.exitFullscreen();
      if (hash !== location.hash) { location.hash = hash; return; }
    }
    if (hash === location.hash) { e.preventDefault(); fromHash(); }
  });
  window.addEventListener('hashchange', fromHash);
  narrow.addEventListener('change', () => {
    if (!narrow.matches && !map.querySelector('[aria-expanded="true"]')) show(groups[0].id);
  });
  show(narrow.matches ? '' : groups[0].id);
  fromHash();

  document.getElementById('decel').innerHTML =
    '<div class="dc-h"><span>Cause</span><span>Deceleration</span><span>Timing</span><span>Contraction pathway</span></div>' +
    decelerations.map(({cause, type, timing, role, part}) => {
      const tag = part ? 'button' : 'div';
      const attrs = part ? `type="button" data-part="${part}"` : '';
      return `<${tag} class="dc" ${attrs}>${[cause, type, timing, role].map(v => `<span>${text(v)}</span>`).join('')}</${tag}>`;
    }).join('');

  const related = k => groups.filter(g => g.blocks?.[k]);
  document.getElementById('ps-shortcuts').innerHTML = groups.map(g => link(g, g.label)).join('');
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
  const flowRow = name => byId.checked.table.rows.find(([key]) => key === name);
  const mriValue = name => flowRow(name)[1];
  const modelValue = name => flowRow(name)[2];
  const optional = byId.assumed.table.rows[0];
  // The numbers and the beat animation use the same posture run for both hearts.
  const {lateral, base, measured} = heartRates;
  const heartViews = [['maternal-heart', '16 236 128 128'], ['fheart', '820 286 64 64']];
  function paper(key, full = false) {
    const [title, url, short = title] = sources[key];
    return `<a class="ps-paper" href="${url}" target="_blank" rel="noopener">${text(full ? title : short)}</a>`;
  }
  function cite(sentence) {
    return text(sentence).replace(/\[(\w+)\]/g, (_, key) => paper(key));
  }
  function showRates(run) {
    const predicted = heartRates[run];
    const heading = {lateral: 'Baseline', base: '30 min', extra: 'Optional fit · 30 min'}[run];
    const rows = measured.map(({name, abbr, delta, source, method, limits}, i) => {
      const [id, view] = heartViews[i];
      const icon = `<svg aria-hidden="true" viewBox="${view}"><use href="#${id}"/></svg>`;
      const label = `<th scope="row" aria-label="${name} heart rate (${abbr})"><span>${icon}<span>${name} </span>${abbr}</span></th>`;
      if (!predicted) return `<tr>${label}<td>Not modeled</td><td>—</td><td>—</td></tr>`;
      const d = predicted[i] - lateral[i];
      const change = (d > 0 ? '+' : '') + d.toFixed(1).replace('-', '−');
      const model = `<b>${predicted[i].toFixed(1)}</b> (${change})`;
      const caveat = limits ? ' ' + link(byId.data, limits) : '';
      const observation = run === 'lateral' ? 'Reference' : text(delta) + caveat;
      return `<tr>${label}<td>${model}</td><td>${observation}</td>
        <td>${paper(source)} <span>${text(method)}</span></td></tr>`;
    });
    document.getElementById('ps-rates').innerHTML = `<table aria-label="Heart rates and changes from left lateral in beats per minute">
      <thead><tr><th scope="col">Heart rate · bpm</th><th scope="col">Model (Δ)${heading ? ` <span>· ${heading}</span>` : ''}</th>
      <th scope="col">Measured Δ</th>
      <th scope="col">Study &amp; method</th></tr></thead><tbody>${rows.join('')}</tbody></table>`;
  }
  function tour(onStep) {
    const diagram = document.getElementById('diagram');
    const panel = document.getElementById('ps-tour');
    const toggle = document.getElementById('ps-toggle');
    const next = document.getElementById('ps-next');
    const back = document.getElementById('ps-back');
    const rail = panel.querySelector('.ps-rail');
    let index = 0;
    rail.innerHTML = steps.map((s, i) =>
      `<button type="button" aria-label="${i+1}. ${text(s.title)}">${i+1}</button>`).join('');

    let fitting = false;
    const copy = panel.querySelector('.ps-copy');
    function readout([id, state, note, metric], i) {
      const value = note === 'MRI' ? mriValue(metric)
        : metric === 'extraUterus' ? optional[2] : metric ? modelValue(metric) : '';
      return `<div class="ps-readout ps-${state}"><span class="ps-letter">${'AB'[i]}</span>
        <span>${text(labels[id].name)}</span><b>${text(note)} ${text(value)}</b></div>`;
    }
    function content(step) {
      if (fitting) {
        const {parameters, note, refs} = step.fit;
        const rows = Object.values(parameters).map(([symbol, name, value]) =>
          `<div class="ps-readout"><strong>${text(symbol)}</strong><span>${text(name)}</span><b>${text(value)}</b></div>`).join('');
        const [upper, lower] = step.highlights.map(h => mriValue(h[3]));
        return `<p>We used least squares to fit both IVC flows (${text(upper)}, ${text(lower)}) and cardiac output (${text(mriValue('Cardiac output'))}) from ${paper(step.source)}.</p>
          <div class="ps-numbers ps-parameters">${rows}</div><p>${text(note)}</p>${link(byId[refs[0]], refs[1])}`;
      }
      const source = step.source ? paper(step.source, true) : '';
      return `${source}<p>${cite(step.description)}</p>
        <div class="ps-numbers">${step.highlights.map(readout).join('')}</div>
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
      showRates(step.rates);
      Array.from(rail.children).forEach((b, i) => b.setAttribute('aria-current', i === n ? 'step' : 'false'));
      const views = step.fit ? `<div class="seg ps-ivc-views" role="group" aria-label="IVC measurements and model calibration">
        <button type="button" data-ivc-view="mri" aria-pressed="true">MRI measurements</button>
        <button type="button" data-ivc-view="fit" aria-pressed="false">How we fit</button>
      </div>` : '';
      copy.innerHTML = `${views}
        <div class="ps-step-body">${content(step)}</div>`;
      back.disabled = n === 0;
      next.textContent = n === steps.length - 1 ? 'Done' : 'Next';
      onStep(step.phase);
    }
    function fitLabels({K2, K1, g_vl}) {
      const resistance = ([symbol, name, value], y) =>
        `<g transform="translate(41 ${y})"><title>${text(name)}</title>
          <text text-anchor="end">${text(symbol)} <tspan>${text(value)}</tspan></text></g>`;
      // g_vl is a pressure difference across the venous return path, not a third stenosis.
      return `<g class="ps-ivc-fit">
        ${resistance(K2, 379)}${resistance(K1, 460)}
        <g transform="translate(148 411)"><title>${text(g_vl[1])}</title>
          <path d="M-76 -53 H-9 M-77 56 H-9" stroke-dasharray="2 3" opacity=".65"/>
          <path d="M-9 -53 H0 V56 H-9"/>
          <text x="6" y="-7">${text(g_vl[0])}</text>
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
        const {at: [x, y], short, name} = labels[id];
        return `<g transform="translate(${x} ${y})" class="ps-${state}"><title>${text(name)}</title>
          <circle class="cue" r="10"/><circle r="10"/><text class="letter">${'AB'[i]}</text>${short ? `<text x="15">${text(short)}</text>` : ''}</g>`;
      }).join('');
    }
    function close() {
      if (panel.hidden) return;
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
      if (!panel.hidden && e.key === 'Escape' && !document.fullscreenElement) dismiss();
    });
    rail.addEventListener('click', e => {
      const i = Array.from(rail.children).indexOf(e.target);
      if (i >= 0) show(i);
    });
    back.addEventListener('click', () => show(index - 1));
    next.addEventListener('click', () => index === steps.length - 1 ? dismiss() : show(index + 1));
    document.getElementById('ps-replay').addEventListener('click', () => onStep(steps[index].phase, true));
    function pulseRates(squeeze) {
      if (!panel.hidden) return heartRates[steps[index].rates] ?? null;
      // Between the two poses in the looping overview, ease the beat with the narrowing.
      return lateral.map((rate, i) => rate + squeeze * (base[i] - rate));
    }
    return {open: () => show(0), close, drawLabels, pulseRates};
  }

  // Read model endpoints from the same tables shown with the evidence.
  const change = value => parseFloat(value.replace('−', '-')) / 100;
  const flowChange = name => change(modelValue(name));
  const extra = {uterus: change(optional[2]), aorta: change(optional[1]), azygos: change(byId.assumed.extraAzygos)};
  return {annotate, cardLinks, flowChange, tour, extra};
})();
