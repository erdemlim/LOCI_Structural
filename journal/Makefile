journal.pdf: journal.tex $(wildcard figures/*)
	pdflatex -interaction=nonstopmode -halt-on-error journal.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error journal.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error journal.tex | tail -3
clean:
	rm -f journal.aux journal.log journal.out journal.toc
