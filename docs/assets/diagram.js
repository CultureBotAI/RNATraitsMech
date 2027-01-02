// Keep the overview until the reader asks for full size. Mermaid draws
// asynchronously, so measure the diagram when it acquires its natural width.
for (const frame of document.querySelectorAll(".schema-diagram")) {
  const diagram = frame.firstElementChild;
  const toggle = frame.previousElementSibling.querySelector("input");
  function fit() {
    const scale = frame.clientWidth / diagram.offsetWidth;
    toggle.parentElement.hidden = scale >= 1;
    diagram.style.zoom = toggle.checked ? 1 : Math.min(1, scale);
  }
  const observer = new ResizeObserver(fit);
  observer.observe(diagram);
  observer.observe(frame);
  toggle.addEventListener("change", () => {
    fit();
    frame.scrollLeft = (frame.scrollWidth - frame.clientWidth) / 2;
    frame.focus();
  });
}
