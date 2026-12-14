// The payload and SVG are siblings replaced together by each Shiny render.
(() => {
  const ns = 'http://www.w3.org/2000/svg';
  const shapes = new Set('g line rect circle polygon path text tspan title'.split(' '));
  const attrs = new Set(('x y x1 y1 x2 y2 cx cy r rx ry width height d points transform ' +
    'fill stroke stroke-width stroke-linecap stroke-linejoin stroke-dasharray opacity ' +
    'font-size font-weight text-anchor textLength lengthAdjust text-decoration dy dx').split(' '));

  function copyShape(node, parent) {
    if (node.nodeType === Node.TEXT_NODE) {
      parent.append(node.data);
      return;
    }
    const name = node.localName;
    if (name === 'a') { // Preserve the citation text without linking out.
      node.childNodes.forEach(child => copyShape(child, parent));
      return;
    }
    if (!shapes.has(name)) return;
    const style = getComputedStyle(node);
    if (style.visibility === 'hidden' || style.display === 'none') return;
    const shape = document.createElementNS(ns, name);
    for (const {name, value} of node.attributes) {
      if (attrs.has(name) && !/url\s*\(/i.test(value)) shape.setAttribute(name, value);
    }
    // Selection changes these two fills in CSS without replacing the overview.
    if (node.matches('.is-in-comparison > rect:first-child, .is-in-comparison circle') &&
        /^rgba?\(/.test(style.fill)) shape.setAttribute('fill', style.fill);
    if (node.dataset.pairId) shape.setAttribute('data-pair-id', node.dataset.pairId);
    parent.append(shape);
    node.childNodes.forEach(child => copyShape(child, shape));
  }

  function drawing(source, caption) {
    const svg = document.createElementNS(ns, 'svg');
    const {width, height} = source.viewBox.baseVal;
    const lines = [];
    for (const word of caption.split(' ')) {
      if (!lines.length || (lines.at(-1).length + word.length + 1) * 7 > width - 24)
        lines.push(word);
      else lines[lines.length - 1] += ' ' + word;
    }
    const total = height + 16 * lines.length + 8;
    svg.setAttribute('viewBox', '0 0 ' + width + ' ' + total);
    svg.setAttribute('width', width);
    svg.setAttribute('height', total);
    svg.setAttribute('font-family', 'Arial, sans-serif');
    source.childNodes.forEach(child => copyShape(child, svg));
    lines.forEach((line, i) => {
      const text = document.createElementNS(ns, 'text');
      text.setAttribute('x', 12);
      text.setAttribute('y', height + 14 + i * 16);
      text.setAttribute('font-size', 12);
      text.setAttribute('fill', '#526176');
      text.textContent = line;
      svg.append(text);
    });
    return new XMLSerializer().serializeToString(svg);
  }

  function csv(view, rows) {
    const columns = [...Object.keys(view), ...Object.keys(rows[0])];
    function cell(value) {
      let text = String(value ?? '');
      if (typeof value === 'string' && /^\s*[=+@-]/.test(text)) text = "'" + text;
      return '"' + text.replaceAll('"', '""') + '"';
    }
    return '\uFEFF' + columns.join(',') + '\r\n' + rows.map(row => {
      const record = {...view, ...row};
      return columns.map(key => cell(record[key])).join(',');
    }).join('\r\n') + '\r\n';
  }

  function printable(caption, rows) {
    const doc = document.implementation.createHTMLDocument('Primer map');
    const add = (parent, tag, text) => {
      const element = doc.createElement(tag);
      element.textContent = text;
      parent.append(element);
      return element;
    };
    add(doc.head, 'meta', '').setAttribute('charset', 'utf-8');
    add(doc.head, 'style', `
      @page {size:landscape;margin:12mm}
      body{font:10pt/1.35 Arial,sans-serif;color:#172033}
      h1{font-size:14pt}table{width:100%;border-collapse:collapse;table-layout:fixed}
      th:nth-child(2),th:nth-child(3){width:21%}
      th:nth-child(4),th:nth-child(5){width:10%}
      code{display:block;font:9pt/1.35 ui-monospace,Menlo,Consolas,monospace}
      thead{background:#edf2f7}tbody tr:nth-child(even){background:#f8fafc}
      tr{break-inside:avoid}td,th{padding:5pt;vertical-align:top;text-align:left;
      white-space:pre-line;overflow-wrap:anywhere;border-bottom:1px solid #abb5c3}`);
    add(doc.body, 'h1', caption);
    add(doc.body, 'p', 'Coordinates and lengths are in bp. Each length includes both primers, followed by the internal span. Sources follow primer order.');
    const table = add(doc.body, 'table', '');
    const head = table.createTHead().insertRow();
    for (const title of ['Pair', 'Forward (5′–3′)', 'Reverse (5′–3′)', 'Interval', 'Lengths', 'Sources'])
      add(head, 'th', title);
    const body = table.createTBody();
    for (const r of rows) {
      const line = body.insertRow();
      const gap = r.length_status === 'unknown_source_gap';
      const source = dir => r[dir + '_citation'] || r[dir + '_source_key'] || '—';
      add(line, 'th', r.row + '. ' + r.pair_label + '\n' + r.pair_id);
      for (const dir of ['forward','reverse']) {
        const cell = add(line, 'td', '');
        add(cell, 'div', dir === 'forward' ? r.forward_label : r.reverse_primer);
        if (r[dir + '_sequence']) add(cell, 'code', r[dir + '_sequence']);
        add(cell, 'div', r[dir + '_start_bp'] + '–' + r[dir + '_end_bp']);
      }
      add(line, 'td', r.pair_start_bp + '–' + r.pair_end_bp + (r.window_state === 'full' ? '' : '\n' + r.window_state));
      add(line, 'td', r.aligned_amplicon_bp + ' / ' + r.targeted_region_bp +
        (gap ? '\nEncoded span only. Physical length unresolved.' : ''));
      add(line, 'td', [...new Set([source('forward'), source('reverse')])].join('\n'));
    }
    return '<!doctype html>' + doc.documentElement.outerHTML;
  }

  document.addEventListener('click', event => {
    const button = event.target.closest('.primer-direct-exports [data-map-format]');
    if (!button) return;
    const toolbar = button.parentElement;
    const source = toolbar.parentElement.querySelector('svg.primer-map');
    const {view, rows} = JSON.parse(toolbar.dataset.export);
    if (!source || !rows.length) return;
    const caption = [...new Set([view.marker_id, view.coordinate_reference, view.reference_version,
      view.axis_start_bp + '–' + view.axis_end_bp + ' bp', view.scope].filter(Boolean))].join(' · ');
    const format = button.dataset.mapFormat;
    const type = {svg:'image/svg+xml', csv:'text/csv', html:'text/html'}[format];
    const content = format === 'svg' ? drawing(source, caption) :
      format === 'csv' ? csv(view, rows) : printable(caption, rows);
    const link = document.createElement('a');
    link.download = [view.marker_id, view.scope].join('-').replace(/[^a-z0-9_-]+/gi, '-') + '.' + format;
    link.href = URL.createObjectURL(new Blob([content], {type:type + ';charset=utf-8'}));
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 30000);
  });
})();
