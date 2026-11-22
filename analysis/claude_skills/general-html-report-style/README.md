# general-html-report-style

Sub-skill 1 of the project 632 IPF integration skill: house style for all HTML reports (Quarto books, Quarto/R Markdown
documents, plain HTML pages). Rules: `SKILL.md`.

| folder / file | content |
|---|---|
| `assets/` | Crick logo + partner strips (from the Crick PowerPoint template), bioLOGIC icon (`logo.ico`), lockups and symbol |
| `style/snipf632.report.style.css.tmpl` → `snipf632.report.style.css` | Quarto book CSS (images embedded as data URIs) |
| `style/snipf632.plain.style.css.tmpl` → `snipf632.plain.style.css` | CSS for plain (non-Quarto) pages |
| `style/snipf632.theme.scss` | Bootstrap variables for Quarto |
| `style/build_css.py` | builds both CSS files; `--install <book_dir>` copies the design files into a book |
| `style/plain_page.py` | writes a stand-alone page in the house style |
| `style/check_report.py` | post-render check: external loads, broken links, numbering, endings, JS-free layout, folded code |
| `templates/` | `_quarto.yml`, page/chapter templates, `report_authors.yml`, `plain_page.html.template`, R/python report helpers |

    python style/build_css.py                                   # after editing a .css.tmpl
    python style/build_css.py --install <book_dir>              # copy design files into a Quarto book folder
    python style/check_report.py html_local/<book> --quarto <book_dir>/_quarto.yml
