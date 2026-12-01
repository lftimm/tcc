tcc: main.tex
	latexmk -pdf main.tex 
	rm -f *.bbl *.blg *.dvi *.fdb_latexmk *.fls *.log *.out *.aux                                                          
	mv main.pdf tcc.pdf

all: tcc

watch:
	okular tcc.pdf&

.PHONY: watch
