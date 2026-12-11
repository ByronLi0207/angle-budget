'use strict';

(() => {
  const byId = id => document.getElementById(id);
  const data = globalThis.AngleBudgetData;
  const kernel = globalThis.AngleBudgetRisk;
  if (!data || !kernel) {
    byId('load-error').hidden = false;
    return;
  }

  const { riskTerms, rotationMass, riskAt, targetCrossing, doublingProfile, spectrumBudget } = kernel;
  const { n, k, designs, focal } = data;
  const focusIndex = designs.findIndex(row => row.p === n);
  const focus = designs[focusIndex];
  const angleInput = byId('angle');
  const floorInput = byId('floor');
  const targetInput = byId('target');
  const jump = byId('jump');
  const figure = byId('interactive-figure');
  const settings = byId('explorer-settings');
  const threshold = byId('threshold');
  const svg = byId('chart');
  const profileSvg = byId('angle-profile');
  const plotScroll = byId('plot-scroll');
  const cap = Number(angleInput.max);
  const ns = 'http://www.w3.org/2000/svg';
  const formatters = Object.fromEntries([0, 2, 3].map(digits => [digits, new Intl.NumberFormat('en-US', {
    minimumFractionDigits: digits,
    maximumFractionDigits: digits,
  })]));
  const fmt = (value, digits = 2) => formatters[digits].format(value);
  const angleText = (value, digits = 2) => value === null ? '—' : fmt(value, digits) + '°';
  const anglePhrase = value => (value === Number(value.toFixed(2)) ? '' : 'about ') + angleText(value);

  // Hold the logarithmic axis fixed as the inputs move. At any fixed
  // angle, each risk is affine in the floor, so the extremes occur at
  // the slider endpoints and at zero or maximum tilt.
  const plotLimits = designs.flatMap(row => [0, 1].flatMap(floor => {
    const terms = riskTerms(row, k, floor);
    return [terms.aligned, riskAt(terms, cap), row.total];
  }));
  const minExp = Math.floor(Math.log10(Math.min(...plotLimits)));
  const maxExp = Math.ceil(Math.log10(Math.max(...plotLimits)));
  const series = [
    { key: 'isotropic', label: 'Isotropic', color: '#61696f', dash: '5 4' },
    { key: 'aligned', label: 'Aligned', color: '#333333' },
    { key: 'random', label: 'Random median', color: '#949d48', dash: '2 3' },
    { key: 'worst', label: 'Exact worst', color: '#006699' },
  ];
  let targetAngle = null;
  let plotRows = [];
  let profile = null;
  let plottedWidth = 0;
  let profileWidth = 0;

  function addSvg(parent, tag, attributes, content) {
    const element = document.createElementNS(ns, tag);
    for (const [name, value] of Object.entries(attributes)) element.setAttribute(name, value);
    if (content !== undefined) element.textContent = content;
    parent.append(element);
    return element;
  }

  function buildTable(tbody, rows) {
    const contents = document.createDocumentFragment();
    for (const values of rows) {
      const tr = document.createElement('tr');
      values.forEach((value, index) => {
        const cell = document.createElement(index === 0 ? 'th' : 'td');
        if (index === 0) cell.scope = 'row';
        cell.textContent = value;
        tr.append(cell);
      });
      contents.append(tr);
    }
    tbody.replaceChildren(contents);
  }

  function draw(width) {
    if (width <= 0 || plotRows.length === 0) return;
    plottedWidth = width;
    const compact = width < 535;
    svg.classList.toggle('compact', compact);
    const height = compact ? 298 : 344;
    const left = compact ? 49 : 61;
    const top = 35;
    const right = width - 12;
    const bottom = height - 46;
    const minP = designs[0].p;
    const maxP = designs[designs.length - 1].p;
    const x = p => left + (p - minP) * (right - left) / (maxP - minP);
    const y = risk => bottom - (Math.log10(risk) - minExp) * (bottom - top) / (maxExp - minExp);
    const focusX = x(n);
    const focalPoint = plotRows[focusIndex];
    svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
    svg.replaceChildren();
    addSvg(svg, 'title', { id: 'chart-title' }, 'Conditional noise risk by features per observation');
    addSvg(svg, 'desc', { id: 'chart-description' },
      `At interpolation, exact worst risk is ${fmt(focalPoint.worst)}, aligned risk is ${fmt(focalPoint.aligned)}, median random-rotation risk is ${fmt(focalPoint.random)}, and isotropic-reference risk is ${fmt(focalPoint.isotropic)}. The vertical axis uses a logarithmic scale. An expandable table follows the chart.`);
    for (let exp = minExp; exp <= maxExp; exp += 1) {
      const tick = 10 ** exp;
      const tickY = y(tick);
      addSvg(svg, 'line', { x1: left, y1: tickY, x2: right, y2: tickY, stroke: '#e5e5e5' });
      addSvg(svg, 'text', { x: left - 7, y: tickY + 4, 'text-anchor': 'end' },
        tick < 1 ? tick.toFixed(-exp) : fmt(tick, 0));
    }
    for (const ratio of compact ? [0.5, 1, 1.5, 2] : [0.5, 0.75, 1, 1.25, 1.5, 1.75, 2]) {
      const tickX = x(n * ratio);
      addSvg(svg, 'line', { x1: tickX, y1: bottom, x2: tickX, y2: bottom + 4, stroke: '#53585d' });
      addSvg(svg, 'text', { x: tickX, y: bottom + 19, 'text-anchor': 'middle' }, String(ratio));
    }
    addSvg(svg, 'line', { x1: left, y1: bottom, x2: right, y2: bottom, stroke: '#53585d' });
    addSvg(svg, 'line', { x1: focusX, y1: top, x2: focusX, y2: bottom, stroke: '#989fa5', 'stroke-dasharray': '3 4' });
    addSvg(svg, 'text', { x: focusX, y: top - 8, 'text-anchor': 'middle' }, 'p = n');
    addSvg(svg, 'text', { x: left, y: 15, class: 'axis-title' }, 'Excess risk (log scale)');
    addSvg(svg, 'text', { x: (left + right) / 2, y: height - 6, 'text-anchor': 'middle', class: 'axis-title' },
      'Features per observation (p / n)');

    for (const { key, color, dash } of series) {
      const points = plotRows.map(row => `${x(row.p).toFixed(2)},${y(row[key]).toFixed(2)}`).join(' ');
      const attributes = { points, fill: 'none', stroke: color, 'stroke-width': key === 'worst' ? 2.3 : 1.6 };
      if (dash) attributes['stroke-dasharray'] = dash;
      addSvg(svg, 'polyline', attributes);
    }
    for (const { key, color } of series) {
      addSvg(svg, 'circle', { cx: focusX, cy: y(focalPoint[key]), r: 3.8, fill: color, stroke: '#fff', 'stroke-width': 0.8 });
    }
  }

  function updateWidthLegend(focalPoint) {
    const labels = series.map(({ key, label, color, dash }) => {
      const item = document.createElement('li');
      const swatch = addSvg(item, 'svg', { width: 18, height: 8, 'aria-hidden': 'true' });
      const attributes = { x1: 0, y1: 4, x2: 18, y2: 4, stroke: color, 'stroke-width': key === 'worst' ? 2.3 : 1.6 };
      if (dash) attributes['stroke-dasharray'] = dash;
      addSvg(swatch, 'line', attributes);
      item.append(`${label} · ${fmt(focalPoint[key])}`);
      return item;
    });
    byId('width-legend').replaceChildren(...labels);
  }

  function drawProfile(width) {
    if (width <= 0 || profile === null) return;
    profileWidth = width;
    const height = 238;
    const left = 62;
    const right = width - 12;
    const top = 43;
    const bottom = height - 46;
    const { terms, degrees, doubling, endDegrees, values } = profile;
    const { aligned } = terms;
    const reachesDouble = doubling !== null && doubling <= cap;
    const extent = Math.max(degrees, endDegrees);
    const samples = extent === endDegrees ? values : values.map((_, i) => {
      const angle = extent * i / (values.length - 1);
      return { degrees: angle, risk: riskAt(terms, angle) };
    });
    const endMultiple = Math.max(2, riskAt(terms, extent) / aligned);
    const step = 10 ** Math.floor(Math.log10(endMultiple));
    const ceiling = Math.ceil(endMultiple / step) * step;
    const x = angle => left + angle * (right - left) / extent;
    const y = multiple => bottom - Math.log(multiple) * (bottom - top) / Math.log(ceiling);
    const blue = '#006699';
    const currentRisk = riskAt(terms, degrees);

    profileSvg.setAttribute('viewBox', '0 0 ' + width + ' ' + height);
    profileSvg.replaceChildren();
    addSvg(profileSvg, 'title', { id: 'profile-svg-title' }, 'Worst-case risk at interpolation by angle cap');
    addSvg(profileSvg, 'desc', { id: 'profile-svg-description' },
      'At zero rotation the risk is ' + fmt(aligned) + '. At the selected angle of ' + anglePhrase(degrees) +
      ' the worst-case risk is ' + fmt(currentRisk / aligned) + ' times the aligned risk.' +
      (reachesDouble ? ' Risk first doubles at ' + anglePhrase(doubling) + '.' : '') +
      ' The vertical axis shows multiples of the aligned risk on a logarithmic scale.');
    // Keep both ends of the scale labeled and leave room between tick labels.
    const candidates = [2];
    for (let tick = 10; tick < ceiling; tick *= 10) candidates.push(tick);
    const grid = [1];
    for (const tick of candidates) {
      if (y(grid[grid.length - 1]) - y(tick) >= 19 && y(tick) - top >= 19) grid.push(tick);
    }
    grid.push(ceiling);
    for (const tick of grid) {
      const gridY = y(tick);
      addSvg(profileSvg, 'line', {
        x1: left, y1: gridY, x2: right, y2: gridY, stroke: tick === 1 ? '#989fa5' : '#d8dee4',
      });
      addSvg(profileSvg, 'text', { x: left - 6, y: gridY + 4, 'text-anchor': 'end' }, fmt(tick, 0) + '×');
    }
    addSvg(profileSvg, 'polyline', {
      points: samples.map(point => x(point.degrees).toFixed(2) + ',' + y(point.risk / aligned).toFixed(2)).join(' '),
      fill: 'none', stroke: blue, 'stroke-width': '2.3',
    });
    if (reachesDouble) {
      const doubleX = x(doubling);
      const doubleY = y(2);
      const labelLeft = doubleX - left >= 112;
      addSvg(profileSvg, 'line', {
        x1: doubleX, y1: doubleY, x2: doubleX, y2: bottom, stroke: '#989fa5', 'stroke-dasharray': '3 4',
      });
      addSvg(profileSvg, 'circle', { cx: doubleX, cy: doubleY, r: 3.5, fill: blue });
      addSvg(profileSvg, 'text', {
        x: doubleX + (labelLeft ? -7 : 7), y: labelLeft ? doubleY - 8 : Math.min(doubleY + 14, bottom - 4),
        'text-anchor': labelLeft ? 'end' : 'start', class: 'profile-direct', style: 'fill:' + blue,
      }, '2× at ≈' + angleText(doubling));
    }
    addSvg(profileSvg, 'circle', { cx: left, cy: bottom, r: 3.5, fill: '#333333' });
    addSvg(profileSvg, 'circle', {
      id: 'profile-current', cx: x(degrees), cy: y(currentRisk / aligned), r: 5.2,
      fill: 'white', stroke: blue, 'stroke-width': '2',
    });
    addSvg(profileSvg, 'text', { x: left, y: 15, class: 'axis-title' }, 'Risk relative to alignment (log scale)');
    addSvg(profileSvg, 'text', { x: left, y: bottom + 19 }, '0°');
    addSvg(profileSvg, 'text', { x: right, y: bottom + 19, 'text-anchor': 'end' }, angleText(extent));
    addSvg(profileSvg, 'text', {
      x: (left + right) / 2, y: height - 5, 'text-anchor': 'middle',
    }, 'Angle cap');

    const status = byId('profile-readout');
    status.hidden = reachesDouble;
    status.textContent = reachesDouble ? '' : doubling === null
      ? 'Doubling is unreachable through 90° at this spectrum.'
      : 'Doubling needs ' + anglePhrase(doubling) + ', beyond the explorer’s ' + cap + '° cap.';
  }

  function updateFigureTable() {
    if (!byId('plot-data').open) return;
    buildTable(byId('plot-rows'), plotRows.map(row => [
      row.p, fmt(row.aligned), fmt(row.worst), fmt(row.random), fmt(row.isotropic),
    ]));
  }

  function targetMultiplier(text) {
    const value = text.trim();
    const number = /^-?(?:(?:\d+|\d{1,3}(?:,\d{3})+)(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i;
    return number.test(value) ? Number(value.replaceAll(',', '')) : NaN;
  }

  const ownForm = byId('own-risk-form');
  const ownResult = byId('own-risk-result');
  ownForm.addEventListener('input', () => {
    ownResult.textContent = '';
  });
  ownForm.addEventListener('submit', event => {
    event.preventDefault();
    const number = id => targetMultiplier(byId(id).value);
    const singularValues = byId('own-singular-values').value.trim().split(/\s+/).map(targetMultiplier);
    try {
      const { aligned, worst } = spectrumBudget(singularValues, number('own-directions'),
        number('own-low'), number('own-high'), number('own-angle'), number('own-noise'));
      const display = value => Number(value.toPrecision(12));
      ownResult.textContent = `Worst-case risk is ${display(worst)}. Aligned risk is ${display(aligned)}. Both are in squared response units.`;
    } catch (error) {
      ownResult.textContent = error.message;
    }
  });

  function showTarget(terms, multiplier) {
    const outcome = targetCrossing(terms, multiplier, cap);
    targetAngle = outcome.degrees;
    jump.disabled = targetAngle === null;
    jump.textContent = outcome.kind === 'baseline' ? 'Set angle to zero' :
      multiplier === 2 ? 'Set angle to doubling' : 'Set angle to target';
    targetInput.setAttribute('aria-invalid', String(outcome.kind === 'invalid'));
    let message = '';
    switch (outcome.kind) {
      case 'invalid':
        message = multiplier > 0
          ? 'This number is too large. Enter a smaller number.'
          : 'Enter 0 or a larger number, such as 2 or 1,000.';
        break;
      case 'baseline': {
        const relation = outcome.target < terms.aligned ? 'exceeds' : 'meets';
        message = `At ${angleText(0)}, the aligned risk of ${fmt(terms.aligned)} already ${relation} the target of ${fmt(outcome.target)}.`;
        break;
      }
      case 'reachable':
        if (multiplier !== 2) {
          message = `The smallest angle to reach the target risk of ${fmt(outcome.target)} is ${anglePhrase(outcome.degrees)}.`;
        }
        break;
      case 'unreachable':
        message = 'This target is too high even at 90°. Enter a smaller target.';
        break;
      case 'beyond-cap':
        message = `This target needs ${anglePhrase(outcome.fullRangeAngle)}. Enter a smaller target to stay within ${cap}°.`;
        break;
    }
    threshold.hidden = message === '';
    threshold.textContent = message;
  }

  function render() {
    const degrees = angleInput.valueAsNumber;
    const floor = floorInput.valueAsNumber;
    const multiplier = targetMultiplier(targetInput.value);
    const terms = riskTerms(focus, k, floor);
    profile = { ...doublingProfile(terms, cap), terms, degrees };
    showTarget(terms, multiplier);
    byId('angle-value').value = angleText(degrees);
    byId('floor-value').value = fmt(floor, 3);
    angleInput.setAttribute('aria-valuetext', fmt(degrees) + ' degrees');
    floorInput.setAttribute('aria-valuetext', fmt(floor, 3));
    const mass = rotationMass(degrees);
    plotRows = designs.map(row => {
      const components = riskTerms(row, k, floor);
      return {
        p: row.p,
        aligned: components.aligned,
        worst: riskAt(components, degrees),
        random: components.aligned + (components.high - floor) * row.random_increment_p50 * mass,
        isotropic: row.total,
      };
    });
    const worst = plotRows[focusIndex].worst;
    updateWidthLegend(plotRows[focusIndex]);
    byId('figure-title').textContent = `The interpolation peak at ${anglePhrase(degrees)}`;
    byId('readout').textContent = `At p = n and a cap of ${anglePhrase(degrees)}, worst-case risk is ${fmt(worst)}, or ${fmt(worst / terms.aligned)}× the aligned risk of ${fmt(terms.aligned)}.`;
    byId('test-spectrum').textContent = `At p = n, the test eigenvalues are ${fmt(terms.high, 3)} (×${k}) and ${fmt(floor, 3)} (×${n - k}).`;
    draw(svg.clientWidth);
    drawProfile(profileSvg.clientWidth);
    updateFigureTable();
  }

  const focalAngle = document.createElement('strong');
  focalAngle.textContent = angleText(focal.doubling_deg);
  byId('finding').replaceChildren(
    `In this ${n} × ${n} Gaussian design, the smallest angle cap that allows minimum-norm prediction variance to double is about `, focalAngle,
    ` at a test eigenvalue floor of ${fmt(data.defaultFloor, 3)}. The rotation preserves the fitted model and test eigenvalues.`,
  );
  function reset() {
    angleInput.value = data.defaultDegrees;
    floorInput.value = data.defaultFloor;
    targetInput.value = '2';
    render();
  }

  for (const input of [angleInput, floorInput, targetInput]) input.addEventListener('input', render);
  jump.addEventListener('click', () => {
    angleInput.value = String(targetAngle);
    render();
  });
  byId('reset').addEventListener('click', reset);
  byId('plot-data').addEventListener('toggle', updateFigureTable);
  figure.hidden = false;
  settings.hidden = false;
  byId('own-spectrum').hidden = false;
  byId('width-comparison').hidden = false;
  reset();

  const observer = new ResizeObserver(() => {
    if (svg.clientWidth !== plottedWidth) draw(svg.clientWidth);
    if (profileSvg.clientWidth !== profileWidth) drawProfile(profileSvg.clientWidth);
    byId('table-scroll-hint').hidden = plotScroll.scrollWidth <= plotScroll.clientWidth;
  });
  observer.observe(svg);
  observer.observe(profileSvg);
  observer.observe(plotScroll);
  observer.observe(plotScroll.querySelector('table'));
})();
