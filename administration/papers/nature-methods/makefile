sbl:
	pdflatex SBL.tex; bibtex SBL; pdflatex SBL
	pdfjam --outfile SBLb.pdf --paper a4paper SBL.pdf



sblo:
	pdflatex SBL

cov:
	pdflatex cover

sbls:
	cp SBL.pdf ~/posting-papers/16-sbl; cp cover.pdf  ~/posting-papers/16-sbl

all:
	make nat; 
	make cov; 
	make nats


txt:
	pdftotext SBL.pdf SBL.txt; wc SBL.txt


ans:
	pdflatex answers; bibtex answers; pdflatex answers

rr:
	pdflatex rr-8957; bibtex rr-8957; pdflatex rr-8957
