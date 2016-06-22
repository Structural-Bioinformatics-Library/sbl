nat:
	pdflatex natm.tex; bibtex natm; pdflatex natm

nato:
	pdflatex natm

cov:
	pdflatex cover

nats:
	cp natm.pdf ~/posting-papers/16-sbl; cp cover.pdf  ~/posting-papers/16-sbl

all:
	make nat; 
	make cov; 
	make nats


txt:
	pdftotext natm.pdf natm.txt; wc natm.txt


