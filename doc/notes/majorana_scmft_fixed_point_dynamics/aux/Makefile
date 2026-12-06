NOTE := majorana_scmft_fixed_point_dynamics
VERSION := v1.0
AUX := aux
ARCHIVE := archive_builds
JOBNAME := $(NOTE)_$(VERSION)
PDF := $(JOBNAME).pdf

.PHONY: pdf clean distclean

pdf:
	@mkdir -p $(AUX) $(ARCHIVE)
	@for f in $(NOTE)_v*.pdf; do \
		if [ -f "$$f" ] && [ "$$f" != "$(PDF)" ]; then \
			ts=$$(date +%Y%m%d_%H%M%S); \
			mv "$$f" "$(ARCHIVE)/$${f%.pdf}_$$ts.pdf"; \
		fi; \
	done
	@printf '\\newcommand{\\noteversion}{%s}\n\\newcommand{\\notebuildtime}{%s}\n' \
		"$(VERSION)" "$$(date '+%Y-%m-%d %H:%M %z')" > $(AUX)/.build_meta.tex
	BIBINPUTS="$(CURDIR):$(CURDIR)/$(AUX):" \
	BSTINPUTS="$(CURDIR):" \
	latexmk -pdf -bibtex -interaction=nonstopmode -halt-on-error \
		-output-directory=$(AUX) -jobname=$(JOBNAME) $(NOTE).tex
	@cp -f $(AUX)/$(PDF) $(PDF)

clean:
	rm -f $(AUX)/*.aux $(AUX)/*.bbl $(AUX)/*.blg $(AUX)/*.fdb_latexmk \
	      $(AUX)/*.fls $(AUX)/*.log $(AUX)/*.out $(AUX)/*.toc $(AUX)/.build_meta.tex

distclean: clean
	rm -f $(PDF)
