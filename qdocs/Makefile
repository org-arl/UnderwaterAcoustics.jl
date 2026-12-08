all: preview

docs:
	quarto render --output-dir ../docs

preview:
	quarto preview --output-dir ../docs

clean:
	rm -f .gitignore *.html
	rm -rf _site .quarto _freeze
