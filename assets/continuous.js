(() => {
  'use strict';
  const ru = document.documentElement.lang === 'ru';
  const t = (r, e) => ru ? r : e;
  const $ = id => document.getElementById(id);
  const put = (id, value) => { $(id).textContent = value; };
  const fmt = (x, n) => x.toFixed(n).replace('.', t(',', '.'));
  // All printed upper limits are rounded up, in percentage points.
  const pct = x => fmt(Math.ceil(x * 1e7) / 1e5, 5) + t(' %', '%');
  const pad = x => String(x).padStart(2, '0');
  const clock = n => pad(Math.floor(n / 12)) + ':' + pad(n % 12 * 5);
  const green = '#8ce5bd', purple = '#b69afa';
  const phasePlot = $('phasePlot35'), windowPlot = $('windowPlot35');
  const slider = $('cell35'), edge = $('edge35');
  const left = 42, right = 44;
  let rows, peak, adjusted;

  function phaseChart(row) {
    const top = Math.ceil(adjusted.upper288 * 100 / 0.4);
    const ticks = Array.from({length: top + 1}, (_, j) => [j * 0.4, fmt(j * 0.4, 1)]);
    const g = tauAxes('phasePlot35', [0, 24], [0, 0.4 * top],
      [0, 6, 12, 18, 24].map(h => [h, String(h)]), ticks, t('ч', 'h'), left);
    // Each horizontal segment covers a complete cell. No interpolation.
    for (const [key, colour] of [['upper288', purple], ['upper', green]]) {
      const line = [];
      for (const p of rows) {
        line.push([p.phase / 12, 100 * p[key]], [(p.phase + 1) / 12, 100 * p[key]]);
      }
      g.paint(line, colour, 1.25);
    }
    const centre = row.offset / 3600;
    g.marker(centre);
    g.dot(centre, 100 * row.upper288, purple, 4);
    g.dot(centre, 100 * row.upper, green, 4);
    phasePlot.setAttribute('aria-label', t('Общие пределы', 'Overall limits') + ' ' +
      pct(peak.upper) + t(' и ', ' and ') + pct(adjusted.upper288));
  }

  function windows() {
    const w = windowPlot.clientWidth, h = windowPlot.clientHeight;
    const scale = window.devicePixelRatio || 1;
    windowPlot.width = Math.round(w * scale);
    windowPlot.height = Math.round(h * scale);
    const c = windowPlot.getContext('2d');
    c.setTransform(scale, 0, 0, scale, 0, 0);
    const x = time => 38 + (w - 53) * time / 2880;
    const bottom = h - 26;
    c.font = '12px Menlo, monospace';
    c.textAlign = 'center';
    for (const m of [0, 12, 24, 36, 48]) {
      c.fillStyle = '#29292e';
      c.fillRect(x(60 * m), 7, 1, bottom - 7);
      c.fillStyle = '#bdbdc6';
      c.fillText(String(m), x(60 * m), h - 6);
    }
    const descriptions = [];
    for (const [sector, exposure, fraction] of [[46, 600, .32], [91, 200, .8]]) {
      const y = bottom * fraction;
      const margin = exposure / 2 + 150 + Number(edge.value);
      const a = x(margin), b = x(2880 - margin);
      const bar = Math.min(24, bottom / 6);
      c.fillStyle = '#ececef';
      c.fillText(String(sector), 16, y + 4);
      c.fillStyle = '#372d52';
      c.fillRect(x(0), y - bar / 2, x(2880) - x(0), bar);
      c.fillStyle = '#1d4939';
      c.fillRect(a, y - bar / 2, b - a, bar);
      c.fillStyle = green;
      for (const xx of [a, b]) c.fillRect(xx - 1, y - bar / 2 - 3, 2, bar + 6);
      const from = fmt(margin / 60, 1), to = fmt(48 - margin / 60, 1);
      c.fillText(from, a, y - bar / 2 - 10);
      c.fillText(to, b, y - bar / 2 - 10);
      descriptions.push(t('Сектор ', 'Sector ') + sector + ' · ' + from + '–' + to + t(' мин', ' min'));
    }
    windowPlot.setAttribute('aria-label', descriptions.join('. '));
  }

  function selectCell() {
    const n = Number(slider.value), row = rows[n];
    const interval = clock(n) + '–' + clock(n + 1);
    put('cell35Out', n);
    put('interval35', interval);
    put('clock35', interval);
    put('upper35', pct(row.upper));
    put('adjusted35', pct(row.upper288));
    put('blocks35', row.blocks46 + ' / ' + row.blocks91);
    put('frames4635', row.frames46);
    put('frames9135', row.frames91);
    const group = row.part === 'data' ? t('четыре исходных бита', 'the four data bits') :
      t('одиннадцать проверочных битов', 'the eleven check bits');
    put('term35', t('Предел в этом интервале определяют ' + group + ' слова № ' + row.word +
      ' в секторе ' + row.sector + '.', 'In this interval ' + group + ' of word ' + row.word +
      ' in sector ' + row.sector + ' set the limit.'));
    slider.setAttribute('aria-valuetext', n + ' · ' + interval + ' HJD · ' + pct(row.upper));
    phaseChart(row);
  }

  function selectEdge() {
    const delta = Number(edge.value);
    rows = window.continuousData.continuous.filter(r => r.edge === delta)
      .sort((a, b) => a.phase - b.phase);
    peak = rows.reduce((a, b) => a.upper > b.upper ? a : b);
    adjusted = rows.reduce((a, b) => a.upper288 > b.upper288 ? a : b);
    put('global35', pct(peak.upper));
    put('globalAdj35', pct(adjusted.upper288));
    put('peak35', t('Максимум', 'Maximum') + ' · ' + peak.phase);
    put('peakAdj35', t('Максимум', 'Maximum') + ' ×288 · ' + adjusted.phase);
    put('drift35', delta === 0 ?
      t('Без дополнительного запаса принимаем период ровно 86 400 с и номинальные границы кадров.',
        'With no extra margin we use a period of exactly 86,400 s and nominal frame edges.') :
      t('Предел сохраняется при отклонении постоянного периода от суток на ±96 мс, если на края кадра достаточно ' +
        (delta - 60) + ' с.', 'The same limit permits a constant period within 96 ms of one day if ' +
        (delta - 60) + ' s covers the timing uncertainty at each edge.'));
    selectCell();
    windows();
  }

  function jump(index) {
    slider.value = String(index);
    selectCell();
  }
  edge.addEventListener('change', selectEdge);
  slider.addEventListener('input', selectCell);
  $('peak35').addEventListener('click', () => jump(peak.phase));
  $('peakAdj35').addEventListener('click', () => jump(adjusted.phase));
  phasePlot.addEventListener('click', event => {
    const box = phasePlot.getBoundingClientRect();
    const x = (event.clientX - box.left - left) / (box.width - left - right);
    if (x >= 0 && x <= 1) jump(Math.min(287, Math.floor(x * 288)));
  });
  window.addEventListener('resize', () => { phaseChart(rows[Number(slider.value)]); windows(); });
  selectEdge();
})();
