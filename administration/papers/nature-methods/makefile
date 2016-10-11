sbl:
	pdflatex SBL.tex; bibtex SBL; pdflatex SBL
	pdfjam --outfile SBLb.pdf --paper a4paper SBL.pdf

sbl:
	pdflatex SBL.tex; bibtex SBL; pdflatex SBL
	pdfjam --outfile SBLb.pdf --paper a4paper SBLb.pdf

sblao:
	pdflatex SBLall

sbla:
	pdflatex SBLall.tex; bibtex SBLall; pdflatex SBLall
	pdfjam --outfile SBLb.pdf --paper a4paper SBLb.pdf


sbls:
	cp SBLall.tex figlocal
	perl -pi.bak -e 's/\{\\figlocal\}\{figlocal\}/\{\\figlocal\}\{.\}/' figlocal/SBLall.tex
	zip SBL.zip -j figlocal/*
	cp SBL.zip SBLall.pdf answers.pdf cover.pdf ~/posting-papers/16-sbl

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
