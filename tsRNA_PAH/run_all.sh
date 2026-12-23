set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
export AATRNA_PROJECT_ROOT="${AATRNA_PROJECT_ROOT:-$ROOT/data}"

(cd "$ROOT/FigB" && Rscript make_FigB_PCA_panels.R)
(cd "$ROOT/FigB" && python fix_pdf_size.py)

(cd "$ROOT/FigC" && Rscript make_FigC.R)

(cd "$ROOT/FigE" && Rscript make_FigE.R)

(cd "$ROOT/FigD" && Rscript make_FigD.R)

(cd "$ROOT/FigF" && Rscript make_FigF_ROC_and_boxplots.R)
(cd "$ROOT/FigF" && Rscript make_FigF_probability_boxplot.R)
(cd "$ROOT/FigG" && python make_FigG_index_severity.py)
