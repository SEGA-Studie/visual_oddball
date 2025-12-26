## Project Environment
This R project uses **`renv`** to manage its package dependencies. The `renv` setup ensures that the exact package versions required for this project are recorded and can be restored easily, making the project reproducible across different machines.

To restore the project environment, simply run:  
renv::restore()

```plaintext
Rproject/
├── renv/
│   ├── .gitignore
│   ├── activate.R
│   └── settings.json
├── scripts/
│   ├── preprocessing.R
│   └── analysis.R
│   └── plot.R
├── data/
│   ├── pupillometry
│   ├── eeg/
│   │   └── bva_export
│   ├── task_data
│   └── sample_description
├── output/
├── .Rprofile
├── README.md
└── renv.lock
```

## Render .Rmd Files

- **Knit button in RStudio**:   
rendered HTML/PDF is saved in the same directory as the script  
- **Console command**:   
saves the document in the folder *output*

```r
rmarkdown::render(
  input = "scripts/visual_oddball_results.Rmd",
  output_dir = "output"
)