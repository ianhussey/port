# MetaBUS source checks

Checks of the most strongly non-PSD MetaBUS correlation matrices against the tables printed in the source articles. For each article:

- `metabus_table*.csv`: the matrix as stored in MetaBUS (`../data/raw/matrixList.RData`).
- `article_table*.csv`: the table transcribed from the article.
- `comparison_table*.csv`: cell-by-cell comparison.

`FINDINGS.md` summarises the results for 21 articles: 10 matrices are MetaBUS extraction errors (mostly dropped minus signs, column shifts, decimals omitted), and 11 printed tables are themselves non-PSD.

`code/` holds one transcription script per article plus shared helpers (`lib.py`). Run them from this folder (`python code/rego.py`). They parse text extracted from the article PDFs (`<ARTICLE>_<Author><Year>.txt`). The PDFs and extracted text are copyrighted and are not in the repository (see `.gitignore`), so the scripts document how each table was transcribed rather than reproduce it from scratch. The CSVs are the record.

Pitfalls when extracting text from these PDFs: Taylor & Francis renders the minus sign as "2", some EWOP articles as "7", and Work & Stress drops it entirely, so every transcription was checked by eye. MetaBUS variable order is not the table order, so cells are matched by variable name.
