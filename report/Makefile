main.pdf: main.tex $(wildcard sections/*.tex tables/*.tex figures/*)
	pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
	pdflatex -interaction=nonstopmode -halt-on-error main.tex | tail -3
clean:
	rm -f main.aux main.log main.out main.toc
