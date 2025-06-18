# Protein-based Organ Clock

## Introduction
This project leverages a support vector machine model to construct an **organ clock** (covering the Body System, Cardiovascular System, Hepatic System, Immune System, Metabolic System, Musculoskeletal System, Pulmonary System, and Renal System), utilizes **SHAP values** (SHapley Additive exPlanations) to analyze feature importance, and develops a high-performance, simplified, and clinically portable model based on feature importance ranking.

---

### Main Objectives
1. Develop an organ clock prediction model, with predictions that can be used to study the relationship between biological rhythms and health.  
2. Use SHAP values to analyze the contribution of model features, helping to explain the prediction results.  
3. Simplified Model Construction: Use SHAP value rankings to reconstruct simplified models that reduce computational cost while improving interpretability.
4. Mortality Sensitivity Analysis: Perform sensitivity analysis by removing mortality-related proteins and reconstruct clocks.
5. User-Specific Models and Webserver: Identify user-specific missing data patterns and build personalized, precise protein clocks with a web-based interface.
---

## **Key Features**

- **Organ Clock Prediction**: Train organ-specific biological aging models using machine learning with five-fold cross-validation.
- **SHAP Value Feature Analysis**: Compute and rank feature importance to explain model predictions.
- **Simplified Model Reconstruction**: Construct leaner models by selecting top-ranked features based on SHAP values.
- **Mortality Sensitivity Analysis**: Explore the impact of mortality-related proteins by excluding them in model reconstruction.
- **Webserver Deployment**: Develop a web-based interface for user-specific clock generation and analysis.
- **Data**: Provide examples easy testing of model functionality.

---
## Project Structure

The project is organized as follows:
```
│
├── README.md                              # Project documentation and instructions
├── requirements.txt                       # Python dependencies list
│
├── 01.poa.pipeline.ipynb                  # Code for organ clock prediction models
│   ├──  01.poa.pipeline.py                # Python script same with `01.poa.pipeline.ipynb`
├── 02.shap.importance.ipynb               # Code for calculating SHAP feature importance values
│   ├──  02.shap.importance.py             # Python script same with `02.shap.importance.ipynb`
├── 03.reduced.model.r                     # Code for building simplified models based on SHAP values
├── 04.mortality.sensitive.poa.ipynb       # Mortality-sensitive POA analysis code
│   ├──  04.mortality.sensitive.poa.py     # Python script for same with `04.mortality.sensitive.poa.ipynb`
├── 05.run.web.pipe.sh                     # Shell script to run `05.retraining.poa.for.web.r`
│   ├──  05.retraining.poa.for.web.r       # R script for retraining the POA model for web deployment
│
├── data/                                   # Directory containing input and example data
│   ├── demo.phenobaData.csv               # Example phenotype data file
│   ├── demo.protData.csv                  # Example protein data file
│   ├── demo.disease.onset.poa.csv         # Example longitudinal data with POA-based gaps
│   ├── demo.all.cros.data.csv             # Example cross-sectional data with POA-based gaps
│   ├── demo.extreme.ager.csv              # Example longitudinal data with POA-based age types
│   ├── death.prot.name.xlsx               # File containing mortality-related protein names
│   ├── Body_POA.joblib                    # Pre-trained Body POA model (example model)
│   ├── FeatureImportance_Body_shap.xlsx   # SHAP output demo showcasing feature importance
│   ├── best_params.joblib                 # Pre-tuned model-specific parameters for each organ
│   ├── demo.user.data.csv                 # Example user data for webserver
│
├── analysis/                               # Directory for analysis scripts
│   ├── association.analysis.crosectional.r    # Cross-sectional association analysis script
│   ├── extremeAger.identification.r          # Script for identifying extreme agers
│   ├── cox.analysis.disease.onset.r          # Cox regression analysis for disease onset
│   ├── km.analysis.r                         # Kaplan-Meier survival analysis script

```
## **Detailed Descriptions of Key Components**

### **1. Data Directory (`data/`)**

This folder contains all input, demo, and supporting data files required for testing, training, and analysis. Each file is briefly described below:

- **`demo.phenobaData.csv`**: Example phenotype data. Contains biological age data for various organs like liver, kidney and ..., which can be used for training and testing models.
- **`demo.protData.csv`**: Example protein feature data. Includes protein expression levels used as features in model training and prediction.
- **`demo.disease.onset.poa.csv`**: A longitudinal dataset containing POA (Phenotype of Aging)-based gaps. Used for tracking health trajectories over time.
- **`demo.all.cros.data.csv`**: A cross-sectional dataset with POA-based gaps. Used for examining static relationships between proteins and phenotypes.
- **`demo.extreme.ager.csv`**: A longitudinal dataset identifying extreme agers based on POA analysis.
- **`death.prot.name.xlsx`**: A list of mortality-related protein names. Used for sensitivity analyses to exclude mortality-related proteins from models.
- **`Body_POA.joblib`**: A pre-trained model for predicting Body POA (Phenotype of Aging). This file is provided as an example for reuse.
- **`FeatureImportance_Body_shap.xlsx`**: SHAP (SHapley Additive exPlanations) output file. Demonstrates feature importance rankings for reduced models based on SHAP values.
- **`best_params.joblib`**: Example hyperparameters data. Typically used to load the optimal configuration for mortality sensitive poa models in subsequent steps. This file is provided as an example for reuse.
- **`demo.user.data.csv`**: Example user data for webserver prediction. Contains sample information and protein data.
------

### **2. Analysis Directory (`analysis/`)**

This folder contains R scripts for statistical and enrichment analyses. These scripts focus on specific research questions and methods:

- **`association.analysis.crosectional.r`**:
  - Analyzes cross-sectional associations between POA-based Gaps and phenotypes.
- **`extremeAger.identification.r`**:
  - Identifies extreme agers, individuals with significantly lower or higher biological age compared to their chronological age.
- **`cox.analysis.disease.onset.r`**:
  - Performs Cox regression analysis to examine the relationship between POA-based Gaps and disease onset.
- **`km.analysis.r`**:
  - Conducts Kaplan-Meier survival analysis for time-to-event data.

------

### **3. Core Scripts**

These scripts implement the main machine learning and statistical workflows in the project.

- **`01.poa.pipeline.ipynb`**:
  - Implements the organ clock prediction pipeline.
  - Includes data preprocessing, feature selection, model training, and evaluation using cross-validation.
  - This notebook is designed to be run step-by-step in a Jupyter Notebook environment.
  - Python script is also provided.
    
- **`02.shap.importance.ipynb`**:
  - Calculates SHAP values to explain feature contributions in trained models.
  - This notebook is designed to be run step-by-step in a Jupyter Notebook environment.
  - Python script is also provided.

- **`03.reduced.model.r`**:
  - Constructs simplified models by selecting top-ranked features based on SHAP importance values.
  - Example: Reducing a model from 1000+ features to some important features.
  - This R code can be easily executed using the Rscript command or copied and pasted into the R command line for interactive execution.
    
- **`04.mortality.sensitive.poa.ipynb`**:
  - Performs sensitivity analysis for mortality-related proteins.
  - Example: Rebuilding organ clock predictions while excluding mortality-related proteins to evaluate their impact on the model.
  - This notebook is designed to be run step-by-step in a Jupyter Notebook environment.
  - Python script is also provided.
    
- **`05.run.web.pipe.sh`**:
  - Deploys a web-based application for model deployment.
  - Allows users to upload protein data and receive organ clock predictions in real-time.
  - Ensure the script has executable permissions (chmod +x 05.run.web.pipe.sh) and run it directly from the command line.

------


## Environment Requirements

The project requires the following Python environment and dependencies:

- **Python Version: 3.9.9**
- **Dependencies**:
  ```plaintext
  pandas==2.2.3
  numpy==1.23.5
  scikit-learn==1.6.1
  scipy==1.8.1
  shap==0.45.0
  tqdm==4.66.2
  joblib==1.3.2
  ```

The project also requires the following R environment and packages:

- **R Version: 4.1**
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

For your convinient use
```shell
pip install -r requirements.txt
```

OR

```shell
for pkg in pandas numpy scikit-learn scipy tqdm shap joblib argparse; do
  # Check if the package is already installed
  if pip show $pkg >/dev/null 2>&1; then
    echo "$pkg is already installed."
  else
    echo "$pkg is NOT installed. Installing now..."
    # Install the package if not already installed
    pip install $pkg && echo "Successfully installed $pkg." || echo "Failed to install $pkg."
  fi
done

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
   - Raw input data for organ clock prediction, **with 500 samples randomly selected for demonstration testing**.
   - Data format:
      | eid  | Body   | Cardiovascular | Hepatic | Immune | Metabolic | Musculoskeletal | Pulmonary | Renal   |
      |------|--------|----------------|---------|--------|-----------|------------------|-----------|---------|
      | ID1  | 45.67  | 78.34          | 66.12   | 83.45  | 59.89     | 72.22            | 61.73     | 88.45   |
      | ID2  | 67.89  | 89.12          | 34.67   | 72.48  | 41.56     | 64.98            | 59.74     | 77.23   |

   - **Description**:
     - `Body`, `Cardiovascular`, `Hepatic`, `Immune`, `Metabolic`, `Musculoskeletal`, `Pulmonary`, `Renal` represent the Biological Age calculated based on functional phenotypes.
     - `eid` is the sample ID.

2. **`demo.protData.csv`**:
   - Raw input data for organ clock prediction, **with 500 samples randomly selected for demonstration testing**.
   - Data format:
      | eid  | Protein1 | Protein2 | Protein3 |
      |------|----------|----------|----------|
      | ID1  | 0.34     | 0.56     | 1.12     |
      | ID2  | 0.67     | 0.89     | 0.45     |
     
   - **Description**:
     - `Protein1`, `Protein2`, etc., are input features.
     - `eid` is the sample ID.
        
3. **`FeatureImportance_Body_shap.xlsx`**:
   - This file contains SHAP (SHapley Additive exPlanations) results generated by `02.shap_importance.ipynb`, which are used as input parameters for building simplified models in `03.reduced.model.r`.
   - Data format:
      | Feature   | Importance   |
      |-----------|--------------|
      | Protein1  | 0.42957045   |
      | Protein2  | 0.265693864  |
      | Protein3  | 0.197400011  |
      | Protein4  | 0.192345947  |
      | Protein5  | 0.190052803  |
     
   - **Description**: Importance: SHAP value indicating the contribution of the feature to the prediction. Higher values represent greater importance.

4. **`death.prot.name.xlsx`**:
   - Description: This file contains a list of proteins related to mortality. It is used as input for sensitivity analysis in `04.mortality.sensitive.poa.ipynb`.
   - Data format:
      | ProteinNames |
      |--------------|
      | Protein1     |
      | Protein2     |
      | Protein3     |
      | Protein4     |
      | Protein5     |

5. **`demo.disease.onset.poa.csv`**:
   - Description: This file contains individual-level data, including age, sex, ethnicity, POA-based gaps, disease onset information, and disease-survival time, which can be used for longitudinal analyses, such as Cox regression and time-to-event modeling and extreme agers identification.
   - **Here we randomly selected 1000 samples for demonstration testing.**
       
6. **`demo.all.cros.data.csv`**:
   - Description: This file contains individual-level cross-sectional data, including age, sex, ethnicity, POA-based gaps, and health status at a single time point which can be used for exploring static relationships between protein features and health status.
   - **Here we randomly selected 1000 samples for demonstration testing.**
  
7. **`demo.extreme.ager.csv`**:
   - Description: This file contains individual-level data for age type. It includes age, sex, ethnicity, POA-based gaps, disease onset information, and disease-survival time, which can be used in `km analysis.r`.
   - **Here we randomly selected 1000 samples for demonstration testing.**
     
8. **`Body_POA.joblib`**:
   - Description: This file contains a pre-trained body-POA model. To save time, a pre-trained model is provided as the output of `01.poa.pipeline.ipynb` and serves as the input for `02.shap.importance.ipynb`.
  
9. **`best_params.joblib`**:
   - Description: This file contains the best hyperparameters identified during model tuning in `01.poa.pipeline.ipynb`. It serves as the input for subsequent analyses, including sensitivity analysis in `04.mortality.sensitive.poa.ipynb`.

10. **`demo.user.data.csv `**:
   - Description: This file offers example user's data for web-server testing.
   - **Here we simulated 100 samples for model testing.**
     
---
## Usage Guide

### 1. Organ Clock Prediction Model

- **Input Data Requirements**:  
  - Data format: `csv` file.  
  - Protein data, with the first column as `eid`.  
  - PhenoBA data, with the first column as `eid`.

- **Output**:  
  - Predicted organ biological age values by the POA model.
  - POA Model Performance Statistics.
  - Well-trained POA model.
  - Well-tuned hyperparameters.

---

### 2. SHAP Value Calculation

- **Load POA Model and Protein Data**:  
  - **Data**: Protein data and the trained model from `01.poa.pipeline.ipynb`.  
  - Ensure that the protein data includes the first column as `eid`, and the samples match the training dataset in terms of feature names, order, and structure.

- **Note**:  
  - SHAP value calculation is **time-consuming**.  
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

------

### 4. Sensitive Analysis for Information Gain from Proteins

- **Load Model and Data**:  
  - Protein data: `demo.protData.csv` (protein features for input).
  - Phenotype data: `demo.phenobaData.csv` (target variables for prediction).
  - Mortality-related proteins: `death.prot.name.xlsx` (to identify proteins for exclusion,already provided in the dataset for convenient use)
  - Pre-tuned hyperparameters: `best_params.joblib` (already provided in the dataset for convenient use) 

- **Output**:  
  - Predicted organ clock values by the Mortality Reduced Model.  
  - Metrics for the Mortality Reduced POA Model.  

------

### 5. Customized POA Model Provided for Users via Webserver

- **Data**:
  - Training set: `ukbb.prot.data` (protein features for input).
  - Training target: `ukbb.phenoBA.data`  (target variables for prediction).
  - User-Provided Data: Individual-level protein expression data uploaded by users (must follow a pre-defined format)

- **Process**:
  - User Data Quality Control: The system compares the proteins in the user-provided dataset with those present in the `ukbb.prot.data` and then follow the same QC steps with POA model.
  - Model Training: The webserver dynamically retrains the POA model using the user's protein matched data in ukbb dataset.
  - Prediction：The re-trained POA model is applied to the user-provided protein data to generate organ-specific biological age predictions.
   
- **Output**:
  - Predicted Biological Ages.
    
- **Details**:
    https://www.biosino.org/poa/index
    The website is already publicly available. If you encounter any issues accessing the site, please contact our technical support at **honor@picb.ac.cn**.

- **Note**:
  **Due to UKBB data restrictions, we are unable to provide the complete individual-level dataset. The training set used in this example is for demonstration purposes only. Final results should be based on the web server.**

- **Usage Example**:
    ```shell
    ./05.run.web.pipe.sh
    ```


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


