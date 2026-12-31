// Draws one contig's read-depth track: a line of windowed mean depth
// against position, the low-depth threshold as a dashed line, uncovered
// stretches shaded red and, where given, the plastome regions as
// labelled background bands. Waits for its container to have a width
// (renderWhenSized), because the tab pane starts hidden.
function renderDepthChart(elId, track) {
  var el = document.getElementById(elId);
  if (!el || typeof Plotly === 'undefined') return;

  renderWhenSized(el, function() {
    var size = track.window_size;
    var starts = track.windows.map(function(_, i) { return i * size + 1; });
    var ends = starts.map(function(s) { return Math.min(s + size - 1, track.length); });
    var x = starts.map(function(s, i) { return (s + ends[i]) / 2; });
    var hover = track.windows.map(function(v, i) {
      var range = starts[i].toLocaleString();
      if (ends[i] > starts[i]) range += '–' + ends[i].toLocaleString();
      return range + ' bp: ' + v + '×';
    });
    var yMax = Math.max(Math.max.apply(null, track.windows), track.low_depth || 0, 1) * 1.15;

    var shapes = [];
    var annotations = [];
    track.bands.forEach(function(band) {
      shapes.push({
        type: 'rect', layer: 'below', yref: 'paper', y0: 0, y1: 1,
        x0: band.start, x1: band.end,
        fillcolor: band.color, opacity: 0.25, line: { width: 0 },
      });
      annotations.push({
        x: (band.start + band.end) / 2, yref: 'paper', y: 1,
        yanchor: 'bottom', text: band.name, showarrow: false,
        font: { size: 12 },
      });
    });
    track.zero_depth_runs.forEach(function(run) {
      shapes.push({
        type: 'rect', yref: 'paper', y0: 0, y1: 1,
        x0: run[0], x1: run[1],
        fillcolor: '#dc3545', opacity: 0.35,
        line: { width: 1, color: '#dc3545' },
      });
    });
    if (track.low_depth !== null) {
      shapes.push({
        type: 'line', xref: 'paper', x0: 0, x1: 1,
        y0: track.low_depth, y1: track.low_depth,
        line: { color: '#fd7e14', width: 1.5, dash: 'dash' },
      });
      annotations.push({
        xref: 'paper', x: 1, xanchor: 'left', yanchor: 'middle',
        y: track.low_depth, text: 'Low ' + track.low_depth + '×',
        showarrow: false, font: { size: 13, color: '#fd7e14' },
      });
    }

    Plotly.newPlot(el, [{
      x: x, y: track.windows, type: 'scatter', mode: 'lines',
      line: { color: '#1f77b4', width: 1.25 },
      hovertext: hover, hoverinfo: 'text',
    }], {
      xaxis: { title: { text: 'Position (bp)' }, range: [1, track.length], automargin: true },
      yaxis: { title: { text: 'Read depth' }, range: [0, yMax], automargin: true },
      margin: { t: 25, r: 70, l: 50, b: 40 },
      height: 260,
      showlegend: false,
      shapes: shapes,
      annotations: annotations,
    }, { displayModeBar: false, responsive: true }).then(function() {
      new ResizeObserver(function() { Plotly.Plots.resize(el); }).observe(el);
    });
  });
}
