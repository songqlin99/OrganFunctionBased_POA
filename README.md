# Protein-based Organ Clock

## Introduction
This project leverages a support vector machine model to construct an **organ clock** (covering the Body System, Cardiovascular System, Hepatic System, Immune System, Metabolic System, Musculoskeletal System, Pulmonary System, and Renal System), utilizes **SHAP values** (SHapley Additive exPlanations) to analyze feature importance, and develops a high-performance, simplified, and clinically portable model based on feature importance ranking.

---

### Main
1. Develop an organ clock prediction model, with predictions that can be used to study the relationship between biological rhythms and health.  
2. Use SHAP values to analyze the contribution of model features, helping to explain the prediction results.  
3. Construct a simplified model based on SHAP value feature ranking to reduce computational cost and improve interpretability.

---

## Features
- **Organ Clock Prediction**: Build a robust organ aging clock using five-fold cross-validation with input data through a machine learning model.
- **SHAP Value Analysis**: Calculate the importance of each feature in the model.  
- **Simplified Model Reconstruction**: Build a simplified model by ranking features based on SHAP values and selecting the most important ones.  
- **Demo Data**: Provide example data for users to test the code and model functionality.

---

## Project Structure

The project is organized as follows:

## Project Structure

The project is organized as follows:

├── data/                                   # Directory containing input and demo data
│   ├── demo.phenobaData.csv               # Example phenotype data file
│   ├── demo.protData.csv                  # Example protein data file
│   ├── FeatureImportance_Body_shap.xlsx   # SHAP output demo for reduced models
│
├── analysis/                               # Directory for analysis scripts
│   ├── association.analysis.crosectional.r    # Cross-sectional association analysis
│   ├── functional.enrichment.r               # Functional enrichment analysis
│   ├── subcellular.enrichment.r              # Subcellular enrichment analysis
│   ├── tissue.specific.enrichment.r          # Tissue-specific enrichment analysis
│   ├── extremeAger.identification.r          # Identification of extreme agers
│   ├── km.analysis.r                         # Kaplan-Meier survival analysis
│   ├── disease.prevalence.comparison.r       # Disease prevalence comparison
│
├── plot/                                  # Directory for figure generation scripts
│   ├── fig1.r                             # Script for generating Figure 1
│   ├── fig2.r                             # Script for generating Figure 2
│   ├── fig3.r                             # Script for generating Figure 3
│
├── 01.poa.pipeline.ipynb                  # Organ clock prediction model code
├── 02.shap.importance.ipynb               # Code for calculating SHAP values
├── 03.reduced.model.r                     # Code for constructing simplified models based on SHAP values
├── 04.cox.analysis.disease.onset.r        # Cox regression analysis script for disease onset
├── 05.mortality.sensitive.poa.py          # Mortality-sensitive POA analysis script
├── 06.webserver.r                         # Web server implementation for model deployment
│
├── requirements.python.txt                # Python dependency list
├── README.md                              # Project documentation and instructions

```

## Environment Requirements

The project requires the following Python environment and dependencies:

- **Python Version**: 3.9。x  
- **Dependencies**:
  ```plaintext
  pandas>=1.0.0
  numpy>=1.18.0
  scikit-learn>=0.24.0
  scipy>=1.4.0
  shap>=0.39.0
  tqdm>=4.60.0
  joblib>=1.0.0
  ```

The project also requires the following R environment and packages:

- **R Version**: 4.x  
- **Packages**:
  ```plaintext
  readxl
  glmnet
  leaps
  caret
  data.table
  dplyr
  tidyr
  MASS
  writexl
  ```

### Installing Dependencies

#### Install Python Dependencies:
```bash
pip install -r requirements.python.txt
```

#### Install R Dependencies:
Run the following code in R to install all required packages:
```R
# Install required R packages
packages <- c("readxl", "glmnet", "leaps", "caret", "data.table", 
              "dplyr", "tidyr", "MASS", "writexl")

# Check and install missing packages
installed_packages <- rownames(installed.packages())
for (pkg in packages) {
  if (!(pkg %in% installed_packages)) {
    install.packages(pkg, dependencies = TRUE)
  }
}
```

---
## Example Data Description
### Example Data Files

1. **`demo.phenobaData.csv`**:
   - Raw input data for organ clock prediction.
   - Data format:
      | eid  | Body   | Cardiovascular | Hepatic | Immune | Metabolic | Musculoskeletal | Pulmonary | Renal   |
      |------|--------|----------------|---------|--------|-----------|------------------|-----------|---------|
      | ID1  | 45.67  | 78.34          | 66.12   | 83.45  | 59.89     | 72.22            | 61.73     | 88.45   |
      | ID2  | 67.89  | 89.12          | 34.67   | 72.48  | 41.56     | 64.98            | 59.74     | 77.23   |

   - **Description**:
     - `Body`, `Cardiovascular`, `Hepatic`, `Immune`, `Metabolic`, `Musculoskeletal`, `Pulmonary`, `Renal` represent the Biological Age calculated based on functional phenotypes.
     - `eid` is the sample ID.

2. **`demo.protData.csv`**:
   - Raw input data for organ clock prediction.
   - Data format:
      | eid  | Protein1 | Protein2 | Protein3 |
      |------|----------|----------|----------|
      | ID1  | 0.34     | 0.56     | 1.12     |
      | ID2  | 0.67     | 0.89     | 0.45     |
     
   - **Description**:
     - `Protein1`, `Protein2`, etc., are input features.
     - `eid` is the sample ID.

3. **`FeatureImportance_Body_shap.xlsx`**:
   - Results generated by `02.shap_importance.ipynb`, used as input parameters for `03.reduced.model.r`.
   - Data format:
      | Feature   | Importance   |
      |-----------|--------------|
      | Protein1  | 0.42957045   |
      | Protein2  | 0.265693864  |
      | Protein3  | 0.197400011  |
      | Protein4  | 0.192345947  |
      | Protein5  | 0.190052803  |


---

## Usage Guide

### 1. Organ Clock Prediction Model

- **Input Data Requirements**:  
  - Data format: `csv` file.  
  - Protein data, with the first column as `eid`.  
  - PhenoBA data, with the first column as `eid`.

- **Output**:  
  - Predicted organ biological age values by the POA model.

---

### 2. SHAP Value Calculation

- **Load POA Model and Protein Data**:  
  - **Data**: Protein data and the trained model from `01.poa.pipeline.ipynb`.  
  - Ensure that the protein data includes the first column as `eid`, and the samples match the training dataset in terms of feature names, order, and structure.

- **Note**:  
  - SHAP value calculation is time-consuming.  
  - Feature importance data for the Body POA model is already provided in the dataset for convenient use.

- **Output**:  
  - SHAP values for each organ POA model predictor. These values can be used to interpret the contribution of each feature to the predictions and serve as input parameters for `03.reduced.model.r`.

---

### 3. Reconstruction for the Reduced Model

- **Load Model and Data**:  
  - **Data**: SHAP values from `02.shap_importance.ipynb` and protein data consistent with the input data used in `01.poa.pipeline.ipynb`.

- **Output**:  
  - Predicted organ clock values by the Reduced Model.  
  - Metrics for the Reduced POA Model.  
  - The protein list included in the Reduced Model.

---


### Frequently Asked Questions (FAQ)

**Q1: Can the example data be replaced with custom data?**  
Yes, you can replace `demo*_data.csv` with your own data, but you need to ensure that the data format is consistent.

**Q2: How can I improve the performance of the reduced model?**  
- Try adjusting the threshold for feature selection to retain more features.  
- Tune the model's hyperparameters, such as the depth of decision trees or the learning rate.

---

## Citation

If you use this project, please cite the article associated with it. The DOI is: `doi:...`.

---

## Contributing Guide

We welcome contributions and suggestions!  
Follow these steps to contribute:

1. Fork this repository.  
2. Create a new branch and submit your changes:
   ```bash
   git checkout -b feature/your-feature-name
   git add .
   git commit -m "Add new feature"
   git push origin feature/your-feature-name
   ```
3. Open a Pull Request.

---

## License

This project is open-sourced under the [MIT License](LICENSE).

---

## Contact

- **Author**: Qinglin Song  
- **Email**: songqinglin2021@sibs.ac.cn  
- **GitHub**: songqlin99


