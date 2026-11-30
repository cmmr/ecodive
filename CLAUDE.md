# Standing permissions (set by the repository owner)

- Installing software on the development machine is permitted without
  asking: R packages (CRAN, Bioconductor, from source tarballs), Python
  packages (PyPI, virtualenvs), system packages (apt), and tools built
  from source.
- This explicitly includes downloading, building, installing and running
  reference implementations (for example vegan, phyloseq, ampvis2,
  picante, scikit-learn, QIIME 2 plugins) to generate test fixtures.
  That is part of the work, not a risk to the project.
- Installs go into scratch libraries or virtualenvs, never the system R
  library.
- Pushing to `main` still needs the owner’s approval in the
  conversation.
