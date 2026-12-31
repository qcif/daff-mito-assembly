// Initialises the tooltips of `.info-badge` elements (macros/info-badge.html).
// Badges that open a documentation modal have no tooltip.
function initInfoBadges() {
  document.querySelectorAll('.info-badge:not(.info-badge-modal)').forEach(
    function(el) {
      new bootstrap.Tooltip(el, { customClass: 'info-tooltip' });
    });
}
