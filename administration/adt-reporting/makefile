
all:
	pdflatex yearOne; bibtex yearOne; pdflatex yearOne

supp:
	pdflatex supportLetterYearOne.tex

slides:
	pdflatex slides-adt-reporting-2013.tex; pdflatex slides-adt-reporting-2013.tex

clean:
	rm -rf *aux *bbl *blg *log *out *toc

dicoI:
	pdflatex dicoI.tex
dicoH:
	pdflatex dicoH.tex
dico:
	pdflatex dicoI.tex; pdflatex dicoH.tex

talkI:
	pdflatex talkI.tex
talkH:
	pdflatex talkH.tex
talk:
	pdflatex talkI.tex; pdflatex talkH.tex
