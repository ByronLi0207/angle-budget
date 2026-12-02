'use strict';

(() => {
  const byId = id => document.getElementById(id);
  const data = globalThis.AngleBudgetData;
  const kernel = globalThis.AngleBudgetRisk;
  if (!data || !kernel) {
    byId('load-error').hidden = false;
    return;
  }

  const { riskTerms, rotationMass, riskAt, targetCrossing, doublingProfile } = kernel;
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
  const cap = Number(angleInput.max);
  const ns = 'http://www.w3.org/2000/svg';
  const formatters = Object.fromEntries([0, 2, 3, 4].map(digits => [digits, new Intl.NumberFormat('en-US', {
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
    { key: 'random', label: 'Random median', color: '#949d48', ink: '#595e29', dash: '2 3' },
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
        tick < 1 ? String(tick) : fmt(tick, 0));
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

    const labels = [];
    for (const { key, label, color, ink, dash } of series) {
      const points = plotRows.map(row => `${x(row.p).toFixed(2)},${y(row[key]).toFixed(2)}`).join(' ');
      const attributes = { points, fill: 'none', stroke: color, 'stroke-width': key === 'worst' ? 2.3 : 1.6 };
      if (dash) attributes['stroke-dasharray'] = dash;
      addSvg(svg, 'polyline', attributes);
      const value = focalPoint[key];
      const previous = labels.find(item => item.value === value);
      if (previous) {
        previous.names.push(label);
        previous.color = color;
        previous.ink = ink || color;
      } else {
        labels.push({ value, names: [label], color, ink: ink || color, pointY: y(value) });
      }
    }

    labels.sort((a, b) => a.pointY - b.pointY);
    let position = top + 4;
    for (const label of labels) {
      label.textY = Math.max(position, label.pointY + 4);
      position = label.textY + 19;
    }
    position = bottom - 3;
    for (const label of labels.slice().reverse()) {
      label.textY = Math.min(position, label.textY);
      position = label.textY - 19;
    }
    for (const { value, names, color, ink, pointY, textY } of labels) {
      const name = names.length === series.length ? 'All curves' :
        names.length === 3 && !names.includes('Isotropic') ? 'Fixed spectrum' :
        names.length > 1 ? 'Overlapping curves' : names[0];
      const shortNames = {
        'Fixed spectrum': 'Fixed test',
        'Overlapping curves': 'Overlap',
        'Random median': 'Random p50',
      };
      addSvg(svg, 'circle', { cx: focusX, cy: pointY, r: 3.8, fill: color, stroke: '#fff', 'stroke-width': 0.8 });
      addSvg(svg, 'line', { x1: focusX + 4, y1: pointY, x2: focusX + 11, y2: textY - 4, stroke: color });
      addSvg(svg, 'text', { x: focusX + 14, y: textY, class: 'direct-label', style: `fill:${ink}` },
        `${compact ? shortNames[name] || name : name} · ${fmt(value)}`);
    }
  }

  function drawProfile(width) {
    if (width <= 0 || profile === null) return;
    profileWidth = width;
    const height = 230;
    const left = 46;
    const right = width - 12;
    const top = 35;
    const bottom = height - 46;
    const { terms, degrees, doubling, endDegrees, values } = profile;
    const { aligned } = terms;
    const reachesDouble = doubling !== null && doubling <= cap;
    const extent = Math.max(degrees, endDegrees);
    const samples = extent === endDegrees ? values : values.map((_, i) => {
      const angle = extent * i / (values.length - 1);
      return { degrees: angle, risk: riskAt(terms, angle) };
    });
    const endRisk = riskAt(terms, extent);
    const multiple = Math.max(2, endRisk / aligned);
    const x = angle => left + angle * (right - left) / extent;
    const y = risk => bottom - Math.log(risk / aligned) * (bottom - top) / Math.log(multiple);
    const blue = '#006699';
    const currentRisk = riskAt(terms, degrees);

    profileSvg.setAttribute('viewBox', '0 0 ' + width + ' ' + height);
    profileSvg.replaceChildren();
    addSvg(profileSvg, 'title', { id: 'profile-svg-title' }, 'Worst-case risk at interpolation by angle cap');
    addSvg(profileSvg, 'desc', { id: 'profile-svg-description' },
      'At zero rotation the risk is ' + fmt(aligned) + '. At the selected angle of ' + anglePhrase(degrees) +
      ' the risk is ' + fmt(currentRisk) + '.' +
      (reachesDouble ? ' The curve first doubles at ' + anglePhrase(doubling) + '.' : '') +
      ' The vertical axis uses a logarithmic scale.');
    const grid = [1, 2];
    for (let tick = 10; tick <= multiple; tick *= 10) grid.push(tick);
    for (const tick of grid) {
      const gridY = y(tick * aligned);
      addSvg(profileSvg, 'line', {
        x1: left, y1: gridY, x2: right, y2: gridY, stroke: tick === 1 ? '#989fa5' : '#d8dee4',
      });
      addSvg(profileSvg, 'text', { x: left - 6, y: gridY + 4, 'text-anchor': 'end' }, tick + '×');
    }
    addSvg(profileSvg, 'polyline', {
      points: samples.map(point => x(point.degrees).toFixed(2) + ',' + y(point.risk).toFixed(2)).join(' '),
      fill: 'none', stroke: blue, 'stroke-width': '2.3',
    });
    if (reachesDouble) {
      const doubleX = x(doubling);
      const doubleY = y(2 * aligned);
      const labelLeft = doubleX > right - 144;
      addSvg(profileSvg, 'line', {
        x1: doubleX, y1: doubleY, x2: doubleX, y2: bottom, stroke: '#989fa5', 'stroke-dasharray': '3 4',
      });
      addSvg(profileSvg, 'circle', { cx: doubleX, cy: doubleY, r: 3.5, fill: blue });
      addSvg(profileSvg, 'text', {
        x: doubleX + (labelLeft ? -7 : 7), y: doubleY - 8,
        'text-anchor': labelLeft ? 'end' : 'start', class: 'profile-direct', style: 'fill:' + blue,
      }, fmt(2 * aligned) + ' at ≈' + angleText(doubling));
    }
    addSvg(profileSvg, 'circle', { cx: left, cy: bottom, r: 3.5, fill: '#333333' });
    addSvg(profileSvg, 'circle', {
      id: 'profile-current', cx: x(degrees), cy: y(currentRisk), r: 5.2,
      fill: 'white', stroke: blue, 'stroke-width': '2',
    });
    addSvg(profileSvg, 'text', { x: left, y: top - 14, class: 'axis-title' }, 'Risk relative to alignment (log scale)');
    addSvg(profileSvg, 'text', { x: left, y: bottom + 19 }, '0° · ' + fmt(aligned) + ' aligned');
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
        message = 'Enter a nonnegative multiplier that gives a finite risk target.';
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
        message = 'The target risk is unreachable even in the full 90° range.';
        break;
      case 'beyond-cap':
        message = `The target needs ${anglePhrase(outcome.fullRangeAngle)}, beyond the explorer’s ${cap}° cap.`;
        break;
    }
    threshold.hidden = message === '';
    threshold.textContent = message;
  }

  function render() {
    const degrees = angleInput.valueAsNumber;
    const floor = floorInput.valueAsNumber;
    const multiplier = targetInput.valueAsNumber;
    const terms = riskTerms(focus, k, floor);
    profile = { ...doublingProfile(terms, cap), terms, degrees };
    showTarget(terms, multiplier);
    byId('angle-value').value = angleText(degrees);
    byId('floor-value').value = fmt(floor, 3);
    angleInput.setAttribute('aria-valuetext', fmt(degrees, 4) + ' degrees');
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
    byId('figure-title').textContent = `The interpolation peak at ${anglePhrase(degrees)}`;
    byId('readout').textContent = `At p = n and a cap of ${anglePhrase(degrees)}, worst-case risk is ${fmt(worst)}, or ${fmt(worst / terms.aligned)}× the aligned risk.`;
    byId('test-spectrum').textContent = `At p = n, the test eigenvalues are ${fmt(terms.high, 3)} (×${k}) and ${fmt(floor, 3)} (×${n - k}).`;
    draw(svg.clientWidth);
    drawProfile(profileSvg.clientWidth);
    updateFigureTable();
  }

  function renderChecks() {
    const { checks } = data;
    buildTable(byId('check-rows'), [
      ['Largest relative gap vs. Gram solve', checks.maxGramRelative.toExponential(2)],
      ['Largest absolute eigenvalue gap', checks.maxSpectrumAbsolute.toExponential(2)],
      ['Largest absolute interpolation residual', checks.maxFitAbsolute.toExponential(2)],
      ['Random feasible subspaces inside the envelope', `${checks.feasibleCount} / ${checks.feasibleCount}`],
      ['Independent Monte Carlo pairs per scenario', fmt(checks.monteCarloReps, 0)],
      ['Largest absolute Monte Carlo discrepancy in standard errors', fmt(checks.maxMonteCarloZ)],
    ]);
    byId('checks-table').hidden = false;
    const randomIntervals = [
      focus.random_5_p50_lo, focus.random_5_p50_hi,
      focus.random_5_p90_lo, focus.random_5_p90_hi,
    ];
    const hasIntervals = randomIntervals.every(Number.isFinite);
    const medianInterval = hasIntervals ? ` (95% interval ${fmt(randomIntervals[0])}–${fmt(randomIntervals[1])})` : '';
    const p90Interval = hasIntervals ? ` (95% interval ${fmt(randomIntervals[2])}–${fmt(randomIntervals[3])})` : '';
    byId('random-study').textContent = `At p = n and the default floor, ${checks.randomDraws} random rotations at the same ${data.defaultDegrees}° angle give median risk ${fmt(focus.random_5_p50)}${medianInterval} and 90th-percentile risk ${fmt(focus.random_5_p90)}${p90Interval}. The exact worst-case rotation at that angle gives risk ${fmt(focus.risk_5)}.`;
    byId('random-study').hidden = false;
  }

  function renderStudy() {
    const size = Number(byId('sample-size').value);
    const study = data.repeated.filter(row => row.n === size);
    byId('study-caption').textContent = `Table 2. Doubling angles for ${study[0].designs} designs at n = p = ${size}`;
    buildTable(byId('study-rows'), study.map(row => [
      fmt(row.low, 3), angleText(row.p10_deg, 3), angleText(row.median_deg, 3), angleText(row.p90_deg, 3),
      `${row.unreachable_24} / ${row.designs}`, `${row.unreachable_90} / ${row.designs}`,
    ]));
  }

  const focalAngle = document.createElement('strong');
  focalAngle.textContent = angleText(focal.doubling_deg);
  byId('finding').replaceChildren(
    `In this ${n} × ${n} Gaussian design, the smallest angle cap that allows minimum-norm prediction variance to double is about `, focalAngle,
    ` at a test eigenvalue floor of ${fmt(data.defaultFloor, 3)}. The rotation preserves the fitted model and test eigenvalues.`,
  );
  const focalStudy = data.repeated.find(row => row.n === n && row.low === data.defaultFloor);
  if (focalStudy) {
    const percentileInterval = Number.isFinite(focal.design_percentile_lo) && Number.isFinite(focal.design_percentile_hi) ?
      ` (95% exact binomial interval ${fmt(focal.design_percentile_lo)}%–${fmt(focal.design_percentile_hi)}%)` : '';
    const lowerBound = Math.floor(focalStudy.lower_bound_deg * 1000) / 1000;
    byId('focal-study').textContent = `At the illustrated floor, the n = ${n} designs have a median doubling angle of ${angleText(focalStudy.median_deg, 3)}. Every reachable doubling angle at this floor is at least ${angleText(lowerBound, 3)} (rounded down). In the repeated designs, ${fmt(focal.design_percentile, 0)}%${percentileInterval} double by the illustrated angle of ${angleText(focal.doubling_deg, 3)}.`;
  }
  for (const size of new Set(data.repeated.map(row => row.n))) {
    const option = new Option(`n = p = ${size}`, size);
    byId('sample-size').add(option);
  }
  byId('sample-size').value = String(n);
  byId('sample-size').addEventListener('change', renderStudy);
  renderStudy();
  byId('repeated-study').hidden = false;
  renderChecks();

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
  byId('width-comparison').hidden = false;
  reset();

  const observer = new ResizeObserver(() => {
    if (svg.clientWidth !== plottedWidth) draw(svg.clientWidth);
    if (profileSvg.clientWidth !== profileWidth) drawProfile(profileSvg.clientWidth);
  });
  observer.observe(svg);
  observer.observe(profileSvg);
})();
