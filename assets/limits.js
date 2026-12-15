(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const ru = document.documentElement.lang === 'ru';
  const text = (a, b) => ru ? a : b;
  const fmt = (x, digits = 4) => x.toFixed(digits).replace('.', text(',', '.')).replace('-', '−');
  const mass = $('mass47'), slider = $('radius47'), stop = $('stop47');
  const green = '#8ce5bd', violet = '#bd9aff', pink = '#ff85c6', white = '#f2f2f4';
  const xmin = .45, xmax = 1.35, ymax = 2;
  const masses = {low: .5, horizon: Math.SQRT1_2, split: .74, critical: 4 / Math.sqrt(27), high: .85};
  let mu, xs, xm, turns, x;
  const U = r => r*r + mu*mu / (4*r**4) - 1;

  function root(a, b, positiveLeft) {
    for (let i = 0; i < 60; i++) {
      const m = (a+b) / 2;
      if ((U(m) > 0) === positiveLeft) a = m;
      else b = m;
    }
    return (a+b) / 2;
  }

  function diagram() {
    const ticks = values => values.map(k => [k, fmt(k, Number.isInteger(k) ? 0 : 1)]);
    const g = window.tauAxes('shell47Plot', [xmin, xmax], [-ymax, ymax],
      ticks([.5, .7, .9, 1.1, 1.3]), ticks([-2, -1, 0, 1, 2]), 'x', 31);
    // Draw only physical intervals. The two inner endpoints never get joined across a gap.
    let intervals = [[xmin, xmax]];
    if (turns.length) {
      const lo = turns[0], hi = turns[turns.length-1];
      intervals = [[xmin, lo], [hi, xmax]];
      if (lo < hi) g.paint([[lo,-ymax],[lo,ymax],[hi,ymax],[hi,-ymax]], '#ff85c611', 0);
    }
    g.paint([[xmin, 0], [xmax, 0]], '#6a6a72');
    g.paint([[mu, -ymax], [mu, ymax]], pink, 1.6, [7, 5]);
    if (Math.abs(xs-mu) > 1e-12) g.paint([[xs,-ymax],[xs,ymax]], '#bdbdc6', 1.2, [2, 5]);
    for (const [left, right] of intervals) {
      const curve = Array.from({length: 301}, (_, i) => {
        const r = left + (right-left) * (1 - Math.cos(Math.PI*i/300)) / 2;
        return [r, Math.sqrt(Math.max(0, U(r)))];
      });
      g.paint(curve, green, 2.35);
      g.paint(curve.map(([r,v]) => [r, -v]), violet, 2.35);
    }
    for (const r of turns) g.dot(r, 0, white, 3.5);
    if (Math.abs(x-mu) > 1e-12) g.paint([[x,-ymax], [x,ymax]], '#ffffff82');
    if (U(x) >= -1e-12) {
      const speed = Math.sqrt(Math.max(0, U(x)));
      for (const sign of [1, -1]) {
        g.dot(x, sign*speed, '#050506', 6);
        g.dot(x, sign*speed, speed < 1e-6 ? white : sign > 0 ? green : violet, 4);
      }
    }
  }

  function region() {
    if (U(x) < -1e-12) return text('В этом интервале v² < 0. Классической траектории здесь нет.',
      'In this interval v² < 0. No classical trajectory exists here.');
    if (Math.abs(x-mu) < 1e-12) return mass.value === 'horizon'
      ? text('В точке пересечения горизонтов стенка останавливается. Радиус достигает максимума, знак β₊ сохраняется.',
             'The wall stops at the bifurcation sphere. The radius reaches a maximum and β₊ keeps its sign.')
      : text('На горизонте одно из двух световых расширений равно нулю. При ненулевой скорости разворота здесь нет.',
             'One null expansion vanishes on the horizon. A moving wall does not turn here.');
    if (x < mu) return text('Внутри радиуса горизонта рост возможен в области белой дыры. В чёрной дыре радиус убывает.',
      'Inside the horizon radius, growth is possible in the white hole. In the black hole the radius decreases.');
    if (x < xs) return text('Это обычная внешняя область. Радиус растёт в сторону далёкого наблюдателя.',
      'This is the ordinary exterior. The radius increases towards the distant observer.');
    return text('Стенка уже по другую сторону горла. По направлению к выбранной внешней области радиус сначала убывает.',
      'The wall is already beyond the throat. The radius initially decreases towards the chosen exterior.');
  }

  function show(r) {
    x = r;
    slider.value = x;
    slider.setAttribute('aria-valuetext', fmt(x, 5));
    $('radius47Out').textContent = fmt(x, 5);
    $('speed47').textContent = U(x) < -1e-12 ? text('Нет решения', 'No solution')
      : fmt(Math.abs(U(x)) < 1e-12 ? 0 : Math.sqrt(U(x)), 5);
    $('beta47').textContent = Math.abs(x-xs) < 1e-12 ? '0' : fmt(mu/(2*x*x)-x, 5);
    $('region47').textContent = region();
    diagram();
  }

  function choose() {
    const key = mass.value;
    mu = masses[key];
    xs = key === 'horizon' ? mu : Math.cbrt(mu/2);
    xm = Math.cbrt(mu/Math.SQRT2);
    turns = key === 'critical' ? [xm] : key === 'high' ? [] :
      [key === 'horizon' ? mu : root(mu, xm, true), root(xm, 1, false)];
    stop.disabled = !turns.length;
    stop.textContent = stop.disabled ? 'v ≠ 0' : 'v = 0';
    $('roots47').textContent = turns.length ? turns.map(value => fmt(value)).join(' / ') : '—';
    $('zero47').textContent = fmt(xs, 5);
    $('outcome47').textContent = {
      low: text('Малая ветвь заканчивается коллапсом. Чтобы сжатие сменилось неограниченным ростом, нужно начать на большой ветви за горлом.',
                'The small branch ends in collapse. For contraction to reverse into unbounded growth, the wall must start on the large branch beyond the throat.'),
      horizon: text('На малой ветви остановка и горизонт совпадают. После остановки стенка падает в чёрную дыру.',
                    'On the small branch the turning point lies on the horizon. The wall then falls into the black hole.'),
      split: text('На малой ветви β₊ меняет знак до разворота. Даже после этой смены рост ограничен.',
                  'On the small branch β₊ changes sign before the turn. Growth remains bounded even after this change.'),
      critical: text('Точка равновесия разделяет траектории. Подход к ней занимает бесконечное собственное время.',
                     'An equilibrium separates the trajectories. Approaching it takes infinite proper time.'),
      high: text('Скорость не обращается в нуль. Растущая с малого радиуса ветвь выходит из белой дыры. Сжимающаяся ветвь продолжает падение.',
                 'The velocity never vanishes. Growth from small radii starts in a white hole. A contracting wall keeps collapsing.')
    }[key];
    show(key === 'low' ? .525 : key === 'critical' ? xm : xs);
  }

  mass.addEventListener('change', choose);
  slider.addEventListener('input', () => show(Number(slider.value)));
  $('horizon47').addEventListener('click', () => show(mu));
  $('sign47').addEventListener('click', () => show(xs));
  stop.addEventListener('click', () => {
    if (turns.length) show(turns.length === 2 && x === turns[0] ? turns[1] : turns[0]);
  });
  window.addEventListener('resize', diagram);
  choose();
})();
