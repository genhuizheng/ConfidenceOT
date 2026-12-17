// Zebrafish figure deck (figures only). Run after zf_figure_plot.py: node zf_figure_deck.js <pptx skill dir> (needs pptxgenjs on NODE_PATH).
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.argv[2] + "/scripts/apply_theme.js");
const D = "D:/Xia_lab/CellOT/lineage_validation/app_bio_20261201/fig_zf_application/";
const THEME = { name: "Zebrafish figures", headFontFace: "Arial", bodyFontFace: "Arial",
  colors: { dk1: "333333", lt1: "FFFFFF", dk2: "2C6E9B", lt2: "F3F4F5", accent1: "C0392B", accent2: "2C6E9B",
            accent3: "1A8C8C", accent4: "4E8A6B", accent5: "7D3C98", accent6: "B4702A", hlink: "2C6E9B", folHlink: "7D3C98" } };
(async () => {
  const pres = new pptxgen();
  pres.layout = "LAYOUT_WIDE";               // 13.33 x 7.5 in
  pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
  pres.title = "Zebrafish application figures";
  const C = pres.SchemeColor;
  pres.defineSlideMaster({ title: "FIGURE", background: { color: "FFFFFF" },
    objects: [{ placeholder: { options: { name: "title", type: "title", x: 0.4, y: 0.18, w: 12.5, h: 0.5,
      fontSize: 20, bold: true, color: C.text1, align: "left", valign: "middle", margin: 0 }, text: "" } }],
    slideNumber: { x: 12.5, y: 7.05, w: 0.6, h: 0.3, fontSize: 10, color: C.text1 } });
  const figs = [
    ["Fig. 1 | Cell-state flow: global view (a) and fibroblast / Myelin focus (b)", "Figure_Zebrafish_Overview.png", 7.20, 5.86, "Main figures"],
    ["Fig. 2 | Fibroblast remodelling (a-d) and Schwann-like heterogeneity (e-i)", "Figure_Zebrafish_Biology.png", 7.20, 6.90, "Main figures"],
    ["Supplementary Fig. 1 | Rejected fraction of every author cell type", "Figure_Zebrafish_S_Rejection.png", 5.40, 5.50, "Supplementary"],
  ];
  let sec = null;
  for (const [title, file, w, h, section] of figs) {
    if (section !== sec) { pres.addSection({ title: section }); sec = section; }
    const s = pres.addSlide({ masterName: "FIGURE", sectionTitle: section });
    s.addText(title, { placeholder: "title" });
    const boxW = 12.53, boxH = 6.55, top = 0.80;
    const k = Math.min(boxW / w, boxH / h), iw = w * k, ih = h * k;
    s.addImage({ path: D + file, x: (13.333 - iw) / 2, y: top, w: iw, h: ih, altText: title, objectName: file });
  }
  const out = D + "Figure_Zebrafish_Application.pptx";
  await pres.writeFile({ fileName: out });
  await applyTheme(out, THEME);
  console.log("wrote", out);
})();
