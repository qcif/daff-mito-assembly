// Initialises the tooltips of `.info-badge` elements (macros/info-badge.html).
// They are found by class because a badge that opens a documentation modal
// already uses `data-bs-toggle` for the modal. Those badges show their
// tooltip on hover only, and hide it on click: focus returns to the badge
// when the modal closes, which would otherwise leave the tooltip open.
function initInfoBadges() {
  document.querySelectorAll('.info-badge').forEach(function(el) {
    var opensModal = el.classList.contains('info-badge-modal');
    var tooltip = new bootstrap.Tooltip(el, {
      customClass: 'info-tooltip',
      trigger: opensModal ? 'hover' : 'hover focus',
    });
    if (opensModal) {
      el.addEventListener('click', function() { tooltip.hide(); });
    }
  });
}
