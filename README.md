## Computational Methods

This repository contains coding notebooks and scripts for the UZH course in Computational Methods. <br>
Each weekly folder has the material for that week. Classes 1 to 9 use Python notebooks, and classes 10 and 11 use R scripts. Datasets come from the data folder or Hugging Face. <br>
The notebooks load all data automatically, so there is no need to download or upload anything. The R scripts simulate their own data, so they need no data files either.

## Python notebooks (all classes except 10 and 11)

1. Open a notebook in Google Colab by adding its GitHub path after this URL: `colab.research.google.com/github/giulianoformisano/computational-methods-class/blob/main/`
   For example, for class 1, open: `colab.research.google.com/github/giulianoformisano/computational-methods-class/blob/main/01_Pandas.ipynb`
2. In Google Colab, click "File" → "Save a copy in Drive" before you start. The version you open from here won't be saved.

## R scripts (classes 10 and 11)

These classes run on your own computer, not in Colab, so you need to download the scripts.

1. Install R (https://cran.r-project.org) and RStudio (https://posit.co/download/rstudio-desktop).
2. Download the scripts. Open each `.R` file on GitHub and click "Download raw file" (the download icon at the top right of the file). Alternatively, click "Code" → "Download ZIP" on the repository page to get everything at once.
3. Open the script in RStudio and install the packages once by running this in the console: `install.packages(c("network", "ergm", "igraph"))`
4. Run the script from top to bottom, line by line or section by section.

If R shows the error "figure margins too large", enlarge the Plots pane in RStudio and run the plot again.
