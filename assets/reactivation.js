(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const value = id => $(id).value;
  const put = (id, text) => { $(id).textContent = text; };
  const ru = document.documentElement.lang === 'ru';
  const lang = (a, b) => ru ? a : b;
  const fmt = (x, n) => x.toFixed(n).replace('.', lang(',', '.')).replace('-', '−');
  const pct = x => fmt(x * 100, 3) + lang(' %', '%');
  const mint = '#8ce5bd', violet = '#b69afa';
  const data = window.reactivationData;
  const sources = new Map(data['reactivation-spectra'].map(s => [s.name, s]));
  const optical = $('thresholdPlot37'), mir = $('mirPlot37');
  const margin = 88;
  const range = [-4.25, -.5];
  const irRange = [-.04, .81];
  let rows, pairs;

  function spectra() {
    const t = +value('error37'), b = +value('shift37') / 100;
    const source = sources.get(value('object37'));
    const scenario = data['reactivation-test'].find(r => r.t === t && r.budget === b);
    rows = data.reactivation.filter(r => r.t === t && r.line === 'Hb')
      .sort((a, z) => a.hi - z.hi || a.lo - z.lo);
    const x = scenario.example;
    const g = tauAxes(optical.id, range, [-.75, rows.length - .25],
      [-4, -3, -2, -1].map(v => [v, fmt(v, 0)]),
      rows.map((r, i) => [rows.length - 1 - i, r.name]), 'dex', margin);
    rows.forEach((r, i) => {
      const y = rows.length - 1 - i;
      const lo = r.lo - b, hi = r.hi + b;
      const colour = lo < x && x < hi ? mint : violet;
      const active = r.name === source.name;
      if (active) g.paint([[range[0], y], [range[1], y]], '#323238', 12);
      g.paint([[lo, y], [hi, y]], colour, active ? 5 : 2);
      for (const end of [lo, hi]) {
        g.dot(end, y, colour, active ? 4 : 2.6);
        g.dot(end, y, '#09090c', active ? 2 : 1.3);
      }
    });
    g.marker(x);
    put('best37', scenario.best + ' / ' + scenario.n);
    put('one37', scenario.at_one + ' / ' + scenario.n);
    put('budget37', '±' + fmt(b, 2) + ' dex');
    $('shift37').setAttribute('aria-valuetext', $('budget37').textContent);
    const all = fmt(scenario.critical, 3);
    put('levels37', lang('Минимум разных порогов для всех ядер — ', 'Fewest distinct thresholds covering all nuclei — ') +
      scenario.levels + lang('. Для единого порога нужен допуск сдвига строго выше ', '. One threshold requires an offset budget strictly above ') + all + ' dex.');
    for (const i of [1, 2, 3]) {
      put('epoch' + i + '37', 'MJD ' + source['mjd' + i]);
      put('ratio' + i + '37', pct(10 ** source['log' + i]));
    }
    const row = rows.find(r => r.name === source.name);
    const direction = source.peak ? lang('рост и спад', 'rise then fall') : lang('спад и рост', 'fall then rise');
    const label = source.name + ' · ' + direction + '. ' +
      lang('Интервал порогов ', 'Threshold interval ') + '(' + fmt(row.lo - b, 2) +
      lang(' … ', ', ') + fmt(row.hi + b, 2) + ') dex. ' +
      lang('Пунктир ', 'Dashed line ') + fmt(x, 3) + ' dex (' + pct(10 ** x) + ').';
    put('summary37', label);
    optical.setAttribute('aria-label', label + ' ' + $('best37').textContent);
  }

  function infrared() {
    const t = +value('margin37'), cut = +value('cut37') / 100;
    const later = +value('order37') === 1;
    const name = value('candidate37');
    const raw = data['reactivation-mir'].find(r => r.name === name);
    pairs = data['reactivation-pairs'].filter(r => r.t === t);
    const active = pairs.find(r => r.name === name);
    const keep = r => r.both > cut && (!later || r.gap_days > 0);
    const ticks = [0, .2, .4, .6, .8].map(x => [x, fmt(x, 1)]);
    const g = tauAxes(mir.id, irRange, irRange, ticks, ticks, 'ΔW1', 42);
    g.marker(cut);
    g.paint(irRange.map(x => [x, cut]), '#eeeeef', 1, [2, 4]);
    pairs.forEach(r => g.dot(r.lower1, r.lower2, keep(r) ? mint : violet));
    g.dot(active.lower1, active.lower2, '#fff', 7);
    g.dot(active.lower1, active.lower2, '#09090c', 5.5);
    g.dot(active.lower1, active.lower2, keep(active) ? mint : violet, 3.5);
    put('both37', pairs.filter(keep).length + ' / ' + pairs.length);
    put('cutOut37', fmt(cut, 2) + ' mag');
    $('cut37').setAttribute('aria-valuetext', $('cutOut37').textContent);
    for (const i of [1, 2]) {
      put('w' + i + '37', fmt(raw['w' + i], 2) + ' ± ' + fmt(raw['err' + i], 2));
    }
    put('gap37', (active.gap_days > 0 ? '+' : '') + fmt(active.gap_days, 1));
    const label = name + ' · ' + (keep(active) ? lang('проходит', 'passes') : lang('не проходит', 'does not pass')) +
      '. ' + lang('Начало в ИК ', 'IR reference ') + 'MJD ' + raw.anchor +
      lang(', третий спектр ', ', third spectrum ') + 'MJD ' + sources.get(name).mjd3 + '. ' +
      lang('На графике ', 'Plotted amplitudes ') + fmt(active.lower1, 2) +
      lang(' и ', ' and ') + fmt(active.lower2, 2) + ' mag.';
    put('irText37', label);
    mir.setAttribute('aria-label', label + ' ' + $('both37').textContent);
  }

  for (const id of ['error37', 'object37']) $(id).addEventListener('change', spectra);
  for (const id of ['order37', 'candidate37', 'margin37']) $(id).addEventListener('change', infrared);
  $('shift37').addEventListener('input', spectra);
  $('cut37').addEventListener('input', infrared);
  optical.addEventListener('click', e => {
    const box = optical.getBoundingClientRect();
    const i = Math.round((e.clientY - box.top - 12) * (rows.length + .5) / (box.height - 39) - .75);
    if (!rows[i]) return;
    $('object37').value = rows[i].name;
    spectra();
  });
  mir.addEventListener('click', e => {
    const box = mir.getBoundingClientRect();
    const d = irRange[1] - irRange[0];
    const dist = r => Math.hypot(
      42 + (box.width - 86) * (r.lower1 - irRange[0]) / d - (e.clientX - box.left),
      12 + (box.height - 39) * (irRange[1] - r.lower2) / d - (e.clientY - box.top));
    const closest = pairs.reduce((a, b) => dist(b) < dist(a) ? b : a);
    if (dist(closest) > 22) return;
    $('candidate37').value = closest.name;
    infrared();
  });
  window.addEventListener('resize', () => { spectra(); infrared(); });
  spectra();
  infrared();
})();
