# general-nf-metro-dokumentation-skill

Skill module: nf-core-style tube map (nf-metro 0.7.2) of the analysis steps, shown as the first chapter of the
Quarto report and rendered last. Rules: `SKILL.md`.

    python scripts/build_process_map.py templates/process_map_spec_snipf632.py out process_map   # build + checks
    bash templates/quarto/render_book.sh                                                      # in the book folder

Tested here: nf-metro 0.7.2 on python 3.10 (map built, spur levels checked); Quarto book with the chapter shown first
and rendered last (two-pass render).
