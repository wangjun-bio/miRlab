from pathlib import Path
import fitz

W_CM, H_CM = 2.7412, 3.0038
W_PT, H_PT = W_CM / 2.54 * 72.0, H_CM / 2.54 * 72.0
ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"

files = [
    "FigB_PCA_1_mouse_combined_signature.pdf",
    "FigB_PCA_2_rat_PA_signature.pdf",
    "FigB_PCA_3_rat_RV_signature.pdf",
]

for name in files:
    path = OUT / name
    if not path.exists():
        raise FileNotFoundError(path)
    src = fitz.open(path)
    out = fitz.open()
    page = out.new_page(width=W_PT, height=H_PT)
    page.show_pdf_page(fitz.Rect(0, 0, W_PT, H_PT), src, 0)
    tmp = OUT / (name + ".tmp")
    out.save(tmp, garbage=4, deflate=True)
    out.close()
    src.close()
    tmp.replace(path)

    check = fitz.open(path)
    rect = check[0].rect
    check.close()
    print(f"{name}: {rect.width / 72 * 2.54:.4f} x {rect.height / 72 * 2.54:.4f} cm")

    check = fitz.open(path)
    pix = check[0].get_pixmap(dpi=600)
    pix.save(OUT / name.replace(".pdf", "_from_pdf.png"))
    check.close()
