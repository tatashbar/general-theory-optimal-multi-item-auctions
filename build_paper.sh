#!/bin/sh
set -eu
cd "$(dirname "$0")"
base=general_theory_of_optimal_multi_item_auctions
(
    cd paper
    for i in 1 2 3
    do
        pdflatex -halt-on-error -interaction=nonstopmode "$base.tex" > /dev/null ||
            { tail -40 "$base.log"; exit 1; }
    done
)
python3 -B revision/check_numbering.py --aux "paper/$base.aux"
