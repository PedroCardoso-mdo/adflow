#!/bin/bash
# Build the documentation as one HTML site:
#   - the ADflow manual (doc/, Sphinx, reStructuredText), unchanged;
#   - the transition pages (docs/*.md) as a section "Transition models".
#
# Usage:   bash docs/build_site.sh [output_dir]        (default: doc/_build/site)
# Needs:   sphinx, sphinx_mdolab_theme, numpydoc (doc/requirements.txt) and myst-parser.
#
# Nothing in doc/ or docs/ is modified: the two trees are copied to a temporary
# folder, joined there, and built from there.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${1:-$ROOT/doc/_build/site}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

# 1. The Sphinx manual, without earlier build products.
cp -r "$ROOT/doc/." "$TMP/"
rm -rf "$TMP/_build"

# 2. The Markdown pages. README.md is the landing page of the section.
mkdir "$TMP/transition"
cp "$ROOT"/docs/*.md "$TMP/transition/"
cp -r "$ROOT/docs/figures" "$TMP/transition/figures"
rm -rf "$TMP/transition/figures/src"
mv "$TMP/transition/README.md" "$TMP/transition/index.md"

# 3. Read Markdown, give every heading an anchor, let table cells wrap.
cat >> "$TMP/conf.py" << 'EOF'

# ---- added by docs/build_site.sh ----
extensions.append("myst_parser")
myst_heading_anchors = 4
exclude_patterns.extend(["README.md", "_build"])
html_css_files = list(globals().get("html_css_files", [])) + ["transition_tables.css"]
EOF
cat > "$TMP/_static/transition_tables.css" << 'EOF'
.wy-table-responsive table td, .wy-table-responsive table th { white-space: normal; }
.wy-nav-content { max-width: 1100px; }
EOF

# 4. A second table of contents on the front page.
cat >> "$TMP/index.rst" << 'EOF'

.. toctree::
   :maxdepth: 1
   :caption: Transition models: getting started

   transition/index
   transition/start_here
   transition/solver_explained
   transition/options_explained
   transition/troubleshooting
   transition/low_mach
   transition/validation_overview

.. toctree::
   :maxdepth: 1
   :caption: Transition models: reference

   transition/models
   transition/recipes
   transition/solver_tuning
   transition/options
   transition/validation
   transition/verification
   transition/developer
   transition/tried_and_rejected
EOF

# 5. Build from inside the copy (the option and cost-function lists are written to
#    the current folder). The API page imports the adflow package of this tree.
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
cd "$TMP"
PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}" sphinx-build -b html -q . "$OUT"
touch "$OUT/.nojekyll"
echo "Site written to $OUT (open $OUT/index.html)"
