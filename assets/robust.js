(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const number = id => Number($(id).value);
  const put = (id, value) => { $(id).textContent = value; };
  const ru = document.documentElement.lang === 'ru';
  const text = (r, e) => ru ? r : e;
  const format = (v, digits) => v.toFixed(digits).replace('.', text(',', '.'));
  const pct = v => v < 0 ? text('Нет предела', 'Unbounded') :
    format(Math.ceil(v * 1e7) / 1e5, 5) + text(' %', '%');
  const pad = n => String(n).padStart(2, '0');
  const clock = i => pad(Math.floor(i / 12)) + ':' + pad((i % 12) * 5);
  const colours = ['#8ce5bd', '#b69afa'];
  const data = window.robustData;
  const slider = $('cell36');
  const stars = [2, 3, 4, 6, 8];
  const left = 42;
  let curves, target, largest, holes;

  function drawPhase(current) {
    const maximum = Math.max(...curves[1].map(v => v.upper)) * 100;
    const step = maximum > 1.5 ? 0.5 : maximum > .8 ? .3 : .2;
    const top = Math.ceil((maximum + .01) / step);
    const yTicks = Array.from({length: top + 1}, (_, j) => [step * j, format(step * j, 1)]);
    const g = tauAxes('phasePlot36', [0, 24], [0, step * top],
      [0, 6, 12, 18, 24].map(x => [x, String(x)]), yTicks, text('ч', 'h'), left);
    for (const j of [1 - current.fault, current.fault]) {
      let line = [];
      function finish() {
        if (line.length) g.paint(line, colours[j], j === current.fault ? 1.7 : 1);
        line = [];
      }
      for (const row of curves[j]) {
        const x = row.phase / 12, z = (row.phase + 1) / 12;
        if (!row.rank) {
          finish();
          if (current.fault === j) g.paint([[x, step * top], [z, step * top]], '#ff85c6', 4);
        } else {
          line.push([x, row.upper * 100], [z, row.upper * 100]);
        }
      }
      finish();
    }
    const at = (current.phase + .5) / 12;
    g.marker(at);
    if (current.rank) g.dot(at, current.upper * 100, colours[current.fault], 4);
    else g.dot(at, step * top, '#ff85c6', 4);
    $('phasePlot36').setAttribute('aria-label', text('Общая граница', 'Overall bound') +
      ' · ' + pct(holes ? -1 : largest.upper));
  }

  function cell() {
    const i = number('cell36');
    const interval = clock(i) + '–' + clock(i + 1);
    const row = target[i];
    put('range36', interval);
    put('cell36Out', i);
    put('cellLimit36', pct(row.upper));
    put('blocks36', row.n46 + ' / ' + row.n91);
    put('rank36', row.rank || '—');
    slider.setAttribute('aria-valuetext', i + ' · ' + interval + ' HJD · ' + pct(row.upper));
    const part = row.part === 'data' ? text('исходные биты', 'data bits') :
      text('проверочные биты', 'check bits');
    const n = row.n46 + row.n91;
    let detail = row.rank ?
      text('Для слова № ' + row.word + ' берём значение на месте ' + row.rank +
        ' из ' + n + ' по убыванию. Предел задают ' + part + '.',
        'The ' + part + ' of word ' + row.word + ' set the limit at rank ' +
        row.rank + ' of ' + n + ', counting down from the largest value.') :
      text('В этом интервале даже максимума недостаточно для требуемого покрытия.',
        'Even the largest observation in this interval cannot provide the required coverage.');
    if (holes) {
      detail += text(' Розовые метки обозначают интервалы без предела. Таких интервалов ' +
        holes + ' из 288.', ' Pink marks show the ' + holes + ' of 288 intervals without a bound.');
    }
    put('detail36', detail);
    drawPhase(row);
  }

  function update() {
    const matches = v => v.clock === number('clock36') && v.bias === number('bias36');
    const choice = number('fault36');
    const valid = v => matches(v) && v.fault === choice;
    const pool = data['robust-time'].filter(matches);
    curves = [0, 1].map(j => pool.filter(r => r.fault === j).sort((a, b) => a.phase - b.phase));
    target = curves[choice];
    holes = target.filter(r => !r.rank).length;
    largest = target.reduce((a, b) => b.upper > a.upper ? b : a);
    const fixed = data['robust-time-fixed'].find(valid);
    put('global36', pct(holes ? -1 : largest.upper));
    put('fixed36', pct(fixed.upper));
    put('peak36', holes ? text('Без предела', 'Unbounded') + ' · ' +
      target.find(v => !v.rank).phase : text('Максимум', 'Maximum') + ' · ' + largest.phase);
    const checks = data['robust-time-check'].filter(valid);
    put('evidence36', format(checks.reduce((a, r) => a + r.evidence, 0) / checks.length, 3));
    cell();
  }

  function controls() {
    const idx = number('source36');
    const obs = data['robust-time-exposure'];
    const g = tauAxes('exposurePlot36', [-.5, 4.5], [0, 25],
      stars.map((key, i) => [i, String(key)]), [0, 5, 10, 15, 20, 25].map(x => [x, String(x)]),
      '%', left);
    g.marker(stars.indexOf(idx));
    let gap = 0;
    for (const r of obs) {
      const j = r.sector === 46 ? 0 : 1;
      const mid = stars.indexOf(r.idx) + (j ? .135 : -.135);
      const y = 100 * r.above / r.visits;
      const d = .105;
      g.paint([[mid - d, 0], [mid - d, y], [mid + d, y], [mid + d, 0]],
        r.idx === idx ? colours[j] : colours[j] + '91', 0);
      if (r.idx === idx) {
        put('above' + r.sector + '36', r.above + ' / ' + r.visits);
        gap = Math.max(gap, r.bjd_max_s);
      }
    }
    put('bjd36', format(gap, 3) + text(' с', ' s'));
    $('exposurePlot36').setAttribute('aria-label', text('Источник ', 'Source ') + idx +
      ' · 46 · ' + $('above4636').textContent + ' · 91 · ' + $('above9136').textContent);
  }

  function jump(i) {
    slider.value = String(i);
    cell();
  }
  ['bias36', 'fault36', 'clock36'].forEach(id => $(id).addEventListener('change', update));
  slider.addEventListener('input', cell);
  $('peak36').addEventListener('click', () => jump((holes ? target.find(v => !v.rank) : largest).phase));
  $('old36').addEventListener('click', () => jump(245));
  $('source36').addEventListener('change', controls);
  $('phasePlot36').addEventListener('click', e => {
    const box = e.currentTarget.getBoundingClientRect();
    const f = (e.clientX - box.left - left) / (box.width - left - 44);
    if (f >= 0 && f <= 1) jump(Math.min(287, Math.floor(288 * f)));
  });
  $('exposurePlot36').addEventListener('click', e => {
    const box = e.currentTarget.getBoundingClientRect();
    const f = (e.clientX - box.left - left) / (box.width - left - 44);
    if (f < 0 || f > 1) return;
    $('source36').value = String(stars[Math.min(4, Math.floor(f * 5))]);
    controls();
  });
  window.addEventListener('resize', () => { cell(); controls(); });
  update();
  controls();
})();
