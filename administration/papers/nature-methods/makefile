nat:
	pdflatex natm.tex; bibtex natm; pdflatex natm

nato:
	pdflatex natm

txt:
	pdftotext natm.pdf natm.txt; wc natm.txt

all:
	make nato; make txt
