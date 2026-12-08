# Line Transect Distance Sampling:<br>Interactive Shiny Application <img src="assets/logo.png" align="right" width="250" />

An interactive R Shiny application designed for teaching and practising **Line Transect Distance Sampling** (`Distance::ds()`). Built around a field practical using corks as a biological analogy, this tool guides users from raw field CSV ingestion and automated data cleaning through to exploratory visualisation, detection function modelling, AIC model selection, and results export.

The application is available online on Posit Connect Cloud at [https://florianorgeret-distance-app.share.connect.posit.cloud/](https://florianorgeret-distance-app.share.connect.posit.cloud/), and can also be run locally in RStudio or Positron.

## 1. The Corks Practical

In field ecology, observers rarely detect every individual present in a survey area: detectability decreases as perpendicular distance from the transect line increases. To experience this principle hands-on before working with marine or terrestrial wildlife datasets, students conduct a line transect survey on a lawn using scattered corks.

### Biological Analogy
Each category or colour of cork represents a **distinct biological species** with its own intrinsic detectability profile:
- **Conspicuous categories** (e.g., `Bouchon rose`, `Bouchon bleu`): analogous to large, brightly coloured, or surface-active species (such as fin whales or bottlenose dolphins) that remain visible at greater distances.
- **Cryptic categories** (e.g., `Bouchon liege`, `Bouchon jaune`): analogous to small, elusive, or camouflaged species (such as harbour porpoises) whose detection probability drops sharply just a few metres from the transect line.

### Core Analytical Principles Implemented in the App
1. **Perpendicular Distance Calculation**: Field observers record a declination angle ($\theta$, in degrees) rather than a direct tape measurement. Using the observer's eye height ($h$, in metres), the app computes perpendicular distance ($d$, in metres):
   $$d = h \times \tan\left((90 - \theta) \times \frac{\pi}{180}\right)$$
2. **One Model per Species**: Because detection curves differ across species, users filter the dataset to fit a separate detection function $g(x)$ for each cork category, estimating its **Effective Strip Width** ($\text{ESW} = \hat{\mu} = w \times \hat{P}_a$), density ($\hat{D}$), and total abundance ($\hat{N}$).
3. **Observation Covariates & AIC Selection**: Within a given species, detection probability can also vary with field conditions. Users can incorporate covariates (`obs_name` for observer, `beaufort_id` for sea state, or `visibility`) into the scale parameter of Half-normal (`hn`) or Hazard-rate (`hr`) key functions and compare candidate models via **Akaike's Information Criterion (AIC)** on identical data subsets.
4. **One-Sided vs Two-Sided Transects**: By default, `Distance::ds()` assumes a **two-sided** line transect where observers survey both sides of the line, covering a strip of width $2 \times w$ (covered area $a = 2 \times w \times L$). When observers survey **one side only** (such as `Port` or `Starboard` in SeaScribe to avoid recounting adjacent transects), the effective strip covers only one side ($1 \times w \times L$). Because `Distance::ds()` has no built-in one-sided toggle, halving transect effort ($L / 2$) in a one-sided design gives the exact same covered area as $1 \times w \times L$, correcting density ($\hat{D}$) and abundance ($\hat{N}$) while leaving detection probability ($\hat{P}_a$), $\text{ESW}$, and $\text{AIC}$ unchanged.

## 2. Field CSV Formatting Requirements

The repository includes an anonymised demonstration dataset (`data/corks.csv`) collected across 5 transects ($k = 5$) with two observers (`Alice Martin` and `Bob Bernard`) and two sea-state levels (`beaufort_id` 1 and 2).

### Important Rule Before Uploading Your Own CSV
**Upload the raw `.csv` file exported directly from the field collection app without opening and re-saving it in Microsoft Excel.** On computers set to European locales, Excel frequently replaces commas with semicolons, converts decimal points into commas, and corrupts accented characters (`Windows-1252` vs `UTF-8`). Although the app automatically detects delimiters and encodings, keeping the raw CSV untouched avoids data corruption.

### Expected Columns

The input CSV contains both GPS track fixes (`observation_type == "GPS"`) and object sightings (`observation_type == "USER"`). Do not delete the `GPS` rows, as they are used to compute transect search effort ($L$, in kilometres).

Column headers are automatically standardised on import, so both older `snake_case` exports (e.g., `transect_name`, `gps_latitude`) and newer `Title Case` exports (e.g., `Transect Name`, `GPS Latitude`) are supported out of the box.

| Column Name (`Title Case` equivalent) | Requirement | Description & Valid Format | Example |
| :--- | :--- | :--- | :--- |
| `transect_name` (`Transect Name`) | **Mandatory** | Transect identifier (text or integer). Trial transects starting with `Test` can be excluded via the sidebar checkbox. | `1`, `2`, `T1`, `T2` |
| `observation_type` (`Observation Type`) | **Mandatory** | Must be `GPS` for track points or `USER` for detections (case-insensitive). | `GPS`, `USER` |
| `species_common_name` (`Species Common Name`) | **Mandatory*** | Species or cork colour name. Minor spelling typos and case differences are automatically standardised via fuzzy matching. | `Bouchon rose`, `Bouchon liege` |
| `species_code` (`Species Code`) | Optional* | Fallback code used if `species_common_name` is blank or generic (`Bouchon`). | `ROSE`, `LIEGE` |
| `degree` (`Degree`) | **Mandatory** | Declination angle $\theta$ in degrees for `USER` rows. Must be between **1** and **90** (`90` corresponds to $d = 0\text{ m}$ on the transect line). | `45`, `90` |
| `gps_latitude` (`GPS Latitude`) | **Mandatory** | Latitude in decimal degrees (using a dot `.`) for `GPS` rows. | `46.14774` |
| `gps_longitude` (`GPS Longitude`) | **Mandatory** | Longitude in decimal degrees (using a dot `.`) for `GPS` rows. | `-1.15566` |
| `observer` (`Observer`) | Optional | Observer name. Automatically cleaned and renamed internally to `obs_name` (as `observer` is reserved by the `Distance` package). | `Alice Martin` |
| `count` (`Count`) | Optional | Cluster or group size (defaults to `1` if missing). | `1`, `2` |
| `beaufort_id` (`Beaufort ID`) | Optional | Sea-state / weather code used as an observation covariate. | `1`, `2` |
| `visibility` (`Visibility`) | Optional | Visibility class used as an observation covariate. | `0-300m` |
| `observation_timestamp` (`Observation Timestamp`) | Optional | Timestamp used to order GPS track fixes chronologically along each transect. | `2025-12-03 10:15:00` |
| `position` (`Position`) | Optional | Survey side recorded in SeaScribe (`Port`, `Starboard`, or both). Useful to check whether a transect was counted on one side or both sides. | `Port`, `Starboard` |

*\*At least one of `species_common_name` or `species_code` must be present in the file.*

## 3. How the Application Works

The application follows a four-step workflow in the left sidebar paired with an automated data-quality audit and three analytical tabs in the main panel.

### Sidebar Workflow
1. **Field Data**: Load either a built-in example CSV from `data/` or a custom field CSV. The reader (`read_student_csv()` and `standardise_field_headers()`) automatically detects field separators (`,` or `;`), text encoding (`UTF-8` or `Windows-1252`), and column header conventions (`snake_case` or `Title Case`), and can exclude trial transects prefixed with `Test`.
2. **Survey Parameters**: Define observer eye height $h$ (default `1.65 m`), total study area $A$ (default `0.01 km²`, i.e. 1 hectare), a fallback transect length (default `0.05 km`) applied only when GPS points are missing or stationary, and whether observations were recorded on **one side only** (`Effort / 2`, i.e. $1 \times w \times L$) or **both sides** ($2 \times w \times L$)..
3. **Species & Truncation**: Filter detections by a single species/cork category (or pool all species for initial exploration) and optionally enable right-truncation $w$ (pre-filled with the 90th percentile of observed distances). All transects are preserved in the dataset even when a species has zero sightings on a given transect.
4. **Export Results**: Download two CSV tables for reporting: the cleaned, distance-ready dataset (`cleaned_distance_data_*.csv`) and the fitted model estimates (`distance_sampling_estimates_*.csv`).

### Automated Data Processing (`R/data_prep.R`)
When a dataset is loaded or parameters change, `prepare_ds_data()` executes four steps:
- **Label Standardisation**: Removes hidden control characters, repairs common UTF-8/Latin-1 accent glitches, enriches generic `Bouchon` entries using `species_code`, and merges minor spelling typos via Levenshtein edit distance (`adist()`).
- **Angle & Distance Validation**: Discards detections with missing, zero, negative, or $> 90^\circ$ angles, converts $90^\circ$ angles to $d = 0\text{ m}$ on the transect line, and computes perpendicular distances $d$ in metres.
- **GPS Effort Reconstruction**: Filters invalid coordinates, orders GPS fixes chronologically per transect, builds spatial `LINESTRING` geometries via `sf`, and computes geodesic transect lengths $L$ in kilometres.
- **Quality Audit Banner**: Displays an alert summary at the top of the main panel listing excluded trial transects, rejected angles, $90^\circ$ sightings, malformed GPS fixes, fallback-effort transects, and single-transect ($k = 1$) variance warnings.

### Analytical Tabs
- **Tab 1 (`1. Exploration`)**: Summarises survey effort ($k$, $L$), retained detections ($n$), and encounter rate ($n/L$). Provides an interactive distance histogram (with adjustable bin width and truncation line), covariate boxplots (`Sample.Label`, `obs_name`, `beaufort_id`, `visibility`), a transect-by-transect effort/detection table, and a cleaned label audit table.
- **Tab 2 (`2. Detection Modelling ds()`)**: Fits detection functions via `Distance::ds()` using Half-normal (`hn`) or Hazard-rate (`hr`) key functions (`adjustment = NULL`), optional scale covariates (`~ 1`, `~ obs_name`, `~ beaufort_id`, `~ visibility`), and unit conversion (`meter`, `kilometer`, `square kilometer`). Outputs the fitted detection curve $g(x)$, summary estimates ($\text{AIC}$, $w$, $\hat{P}_a$, $\text{ESW}$), total abundance ($\hat{N}$) and density ($\hat{D}$ in $\text{ind./km}^2$ and $\text{ind./ha}$) with SE, CV, and 95% confidence intervals, a multi-model **AIC comparison table** fitted to the exact same non-missing sample, and the full R `summary(model)` output alongside its equivalent R command.
- **Tab 3 (`3. Prepared Data`)**: Displays `glimpse()` and a table preview of the `Distance::ds()`-formatted data frame (`Region.Label`, `Area`, `Sample.Label`, `Effort`, `object`, `degree`, `distance`, `size`, `species`, `obs_name`, `beaufort_id`, `visibility`, `effort_source`).

## 4. Using the Application Online or Locally in RStudio / Positron

### Online Access (Posit Connect Cloud)
Open the hosted application directly in your browser at [https://florianorgeret-distance-app.share.connect.posit.cloud/](https://florianorgeret-distance-app.share.connect.posit.cloud/). No local R installation is required to explore the built-in `data/corks.csv` dataset or upload your own field CSV file.

### Running Locally in RStudio

#### Step 1: Download the Project Files
Download as a ZIP archive (recommended, no Git knowledge required): At the top of this page, click the green **Code** button, select **Download ZIP**, and extract the folder onto your computer.

Open **RStudio**, then go to **Session > Set Working Directory > Choose Directory...** and select the extracted `distance-app` folder (or open `app.R` directly via **File > Open File...**).

*Side note for Positron or Git users*: In **Positron**, open the extracted folder via **File > Open Folder...**. If you use Git, you can also clone the repository directly in RStudio (**File > New Project... > Version Control > Git**) or Positron (**Git: Clone** in the Command Palette).

#### Step 2: Install Required R Packages
In the RStudio **Console** (or Positron Console), run the following command once to install all required packages:

```r
install.packages(c("shiny", "tidyverse", "Distance", "sf"))
```

#### Step 3: Launch the Application
Open `app.R` in RStudio and click the **Run App** button at the top right of the script editor, or run the following command in the Console:

```r
shiny::runApp()
```

*(In **Positron**, open `app.R` and click the **Run App** play icon in the top-right toolbar, or run `shiny::runApp()` in the Console.)*

The application will open with the built-in `data/corks.csv` dataset ready for exploration and modelling.

## 5. Repository Structure

```text
.
├── app.R                 # Shiny user interface and server logic
├── R/
│   └── data_prep.R       # Data cleaning, fuzzy label matching, distance & GPS effort functions
├── assets/
│   └── logo.png          # Application logo displayed in the README header
├── data/
│   └── corks.csv         # Anonymised demonstration dataset
├── renv.lock             # Locked R package versions for reproducible deployment
├── LICENSE               # Creative Commons Attribution 4.0 International licence
├── README.md             # Project documentation and CSV format guide
└── .gitignore            # Git exclusion rules
```

## Credits

Developed with assistance from AI tools for code refactoring, debugging, and documentation, reviewed and tested by the author.

## Licence

This project is licensed under the [Creative Commons Attribution 4.0 International Licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). See the [LICENSE](LICENSE) file for details.