sbl:
	pdflatex SBL.tex; bibtex SBL; pdflatex SBL
	pdfjam --outfile SBLb.pdf --paper a4paper SBL.pdf

sbl:
	pdflatex SBL.tex; bibtex SBL; pdflatex SBL
	pdfjam --outfile SBLb.pdf --paper a4paper SBL.pdf

sblao:
	pdflatex SBLall

sbla:
	pdflatex SBLall.tex; bibtex SBLall; pdflatex SBLall
	pdfjam --outfile SBLb.pdf --paper a4paper SBLb.pdf


sbls:
	pdf-split-merge.py -c split -a 9 -f SBL.pdf
	cp SBL_1-8.pdf   ~/posting-papers/16-sbl/SBL-main.pdf
	cp SBL_9-11.pdf  ~/posting-papers/16-sbl/SBL-supp.pdf
	cp SBLall.tex send
	perl -pi -e 's/figlocal\//.\//' send/SBLall.tex
	zip SBL.zip -j send/*
	cp SBL.zip SBLall.pdf answers.pdf  ~/posting-papers/16-sbl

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
