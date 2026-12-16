"use strict";

const app = document.getElementById("drawing-app");
const form = document.getElementById("drawing-form");
const status = document.getElementById("form-status");
const preview = document.getElementById("drawing-preview");
const previewFrame = document.getElementById("preview-frame");
const placeholder = document.getElementById("preview-placeholder");
const drawButton = document.getElementById("draw-button");
const downloads = [...document.querySelectorAll(".download-button")];
let previewUrl = null;

const examples = {
  glycan: "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc",
  glycopeptide: "PEPTN[Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc]ITEK",
};

function requestBody(format) {
  return {
    structure: form.elements.structure.value,
    analyte: form.elements.analyte.value,
    orientation: form.elements.orientation.value,
    linkage_labels: form.elements.linkage_labels.value,
    symbol_size: Number(form.elements.symbol_size.value),
    title: form.elements.title.value,
    width: Number(form.elements.width.value),
    height: Number(form.elements.height.value),
    background: form.elements.background.value,
    dpi: Number(form.elements.dpi.value),
    format,
  };
}

async function fetchDrawing(format, download) {
  const body = requestBody(format);
  const suffix = download ? "?download=1" : "";
  const response = await fetch(app.dataset.renderUrl + suffix, {
    method: "POST",
    headers: { "Content-Type": "application/json", "Accept": "*/*" },
    body: JSON.stringify(body),
  });
  if (!response.ok) {
    let message = "The figure could not be generated.";
    try { message = (await response.json()).error || message; } catch (_error) {}
    throw new Error(message);
  }
  return { response, blob: await response.blob(), background: body.background };
}

async function renderPreview() {
  status.className = "status-message";
  status.textContent = "Rendering…";
  drawButton.disabled = true;
  downloads.forEach((button) => { button.disabled = true; });
  try {
    const result = await fetchDrawing("svg", false);
    if (previewUrl) URL.revokeObjectURL(previewUrl);
    previewUrl = URL.createObjectURL(result.blob);
    preview.src = previewUrl;
    previewFrame.dataset.background = result.background;
    preview.hidden = false;
    placeholder.hidden = true;
    status.textContent = "";
    downloads.forEach((button) => { button.disabled = false; });
  } catch (error) {
    status.className = "status-message error";
    status.textContent = error.message;
  } finally {
    drawButton.disabled = false;
  }
}

async function downloadDrawing(format, button) {
  const oldText = button.textContent;
  button.disabled = true;
  button.textContent = "Preparing…";
  status.className = "status-message";
  status.textContent = `Preparing ${format.toUpperCase()} download…`;
  try {
    const result = await fetchDrawing(format, true);
    const disposition = result.response.headers.get("Content-Disposition") || "";
    const match = disposition.match(/filename="([^"]+)"/);
    const filename = match ? match[1] : `pydrawglycan.${format}`;
    const url = URL.createObjectURL(result.blob);
    const link = document.createElement("a");
    link.href = url; link.download = filename; document.body.appendChild(link);
    link.click(); link.remove(); window.setTimeout(() => URL.revokeObjectURL(url), 1000);
    status.textContent = "";
  } catch (error) {
    status.className = "status-message error";
    status.textContent = error.message;
  } finally {
    button.textContent = oldText;
    button.disabled = false;
  }
}

form.addEventListener("submit", (event) => { event.preventDefault(); renderPreview(); });
form.addEventListener("input", () => {
  status.className = "status-message";
  status.textContent = preview.hidden ? "" : "Draw again to update the figure.";
});
form.elements.analyte.addEventListener("change", () => {
  const glycopeptide = form.elements.analyte.value === "glycopeptide";
  form.elements.orientation.disabled = glycopeptide;
  form.elements.orientation.title = glycopeptide ? "Attached glycans are drawn upward." : "";
});
form.elements.analyte.value = "auto";
form.elements.analyte.dispatchEvent(new Event("change"));
document.querySelectorAll("[data-example]").forEach((button) => {
  button.addEventListener("click", () => {
    const type = button.dataset.example;
    form.elements.structure.value = examples[type];
    form.elements.analyte.value = "auto";
    form.elements.analyte.dispatchEvent(new Event("change"));
    form.dispatchEvent(new Event("input"));
  });
});
downloads.forEach((button) => {
  button.addEventListener("click", () => downloadDrawing(button.dataset.format, button));
});
window.addEventListener("beforeunload", () => { if (previewUrl) URL.revokeObjectURL(previewUrl); });
