This is the README file.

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
├── data/
│   └── pupillometry
│   └── eeg
│   └── task_data
│   └── sample_description
├── output/
├── .Rprofile
├── README.md
└── renv.lock