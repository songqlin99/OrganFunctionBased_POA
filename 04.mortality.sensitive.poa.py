import pandas as pd
import numpy as np
from joblib import load, dump
from sklearn.model_selection import RandomizedSearchCV, KFold, train_test_split
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
from sklearn.preprocessing import StandardScaler
from scipy.stats import uniform
from sklearn.svm import SVR
from tqdm import tqdm
import pickle
import joblib
import os


# function for metrics calculation 
def calculate_metrics(y_true, y_pred):
    mse = mean_squared_error(y_true, y_pred)
    rmse = np.sqrt(mse)
    mae = mean_absolute_error(y_true, y_pred)
    r2 = r2_score(y_true, y_pred)
    return {"mse": mse, "rmse": rmse, "mae": mae, "r2": r2}


# Training and validation function
def train_and_validate(X_train, Y_train, X_test, Y_test, selected_parameters, kf):
    """
    Train models and validate them using cross-validation and external testing.

    Parameters:
    - X_train: Training feature data (DataFrame)
    - Y_train: Training target data (DataFrame)
    - X_test: Testing feature data (DataFrame)
    - Y_test: Testing target data (DataFrame)
    - selected_parameters: Dictionary of the best hyperparameters for each target column
    - kf: Cross-validation splitter (e.g., KFold)

    Returns:
    - predictions_train_df: DataFrame containing predictions on the training set
    - statistics_train: Dictionary of cross-validation metrics for the training set
    - predictions_test_df: DataFrame containing predictions on the test set
    - statistics_test: Dictionary of evaluation metrics for the test set
    - saved_models: Dictionary of trained models for each target column
    """
    predictions_train_df = pd.DataFrame(index=X_train.index)
    predictions_test_df = pd.DataFrame(index=X_test.index)
    statistics_train = {}
    statistics_test = {}
    saved_models = {}
    for column in Y_train.columns:
        print(f"Processing column: {column}")
        # Retrieve the best parameters and initialize the model
        best_params = selected_parameters[column]
        model = SVR(**best_params, max_iter=100000)
        # Cross-validation training
        metrics_lists = {key: [] for key in ['mse', 'rmse', 'mae', 'r2']}
        for in_index, out_index in kf.split(X_train):
            X_in, X_out = X_train.iloc[in_index], X_train.iloc[out_index]
            Y_in, Y_out = Y_train.iloc[in_index][column], Y_train.iloc[out_index][column]
            model.fit(X_in, Y_in)
            Y_pred = model.predict(X_out)
            predictions_train_df.loc[X_out.index, column] = Y_pred
            metrics = calculate_metrics(Y_out.values.flatten(), Y_pred)
            for key, value in metrics.items():
                metrics_lists[key].append(value)
        # Record cross-validation metrics
        statistics_train[column] = {key: np.mean(values) for key, values in metrics_lists.items()}
        # External validation
        model.fit(X_train, Y_train[column])
        Y_test_pred = model.predict(X_test)
        predictions_test_df[column] = Y_test_pred
        statistics_test[column] = calculate_metrics(Y_test[column].values, Y_test_pred)
        # Save the model
        model.feature_names_in_ = X_train.columns.tolist()  # Manually save feature names
        saved_models[column] = model
    return predictions_train_df, statistics_train, predictions_test_df, statistics_test, saved_models



# Parameters (adjust these paths as needed for your environment)
phenodata_path = "./data/demo.phenobaData.csv"  # Path to the phenotype data CSV file
protdata_path = "./data/demo.protData.csv"  # Path to the protein data CSV file
best_params_file = "./data/best_params.joblib"  # Path to the pre-saved best parameters
output_dir = "./output/mortality.sensitive"  # Directory to save the results

# 1. Data Preparation
print("Loading data...")
phenodata = pd.read_csv(
    phenodata_path, 
    encoding='utf-8', index_col="eid"
)
protdata = pd.read_csv(
    protdata_path, 
    encoding='utf-8', index_col="eid"
)

best_params=load(best_params_file)

#  mortality related protein remove
mortality_protein = pd.read_excel("./data/death.prot.name.xlsx", engine='openpyxl')
mortality_protein_list = mortality_protein["ProteinName"].dropna().tolist() 
protein_subset = protdata.drop(columns=mortality_protein_list)

# Standardize features
scaler = StandardScaler()
protein_subset_scaled = pd.DataFrame(
    scaler.fit_transform(protein_subset),  # Standardize the subset
    index=protein_subset.index,            # Keep the same index as the original data
    columns=protein_subset.columns         # Keep the same column names
)

print("Protein subset standardized successfully.")

# Align the indices
eid_index = protein_subset_scaled.index.intersection(phenodata.index)
df_X = protein_subset_scaled.loc[eid_index]
df_Y = phenodata.loc[eid_index]

# Split the data
X_train, X_test, Y_train, Y_test = train_test_split(df_X, df_Y, test_size=0.2, random_state=42)

# 2. Model Training and Validation with Saved Parameters
kf = KFold(n_splits=5, shuffle=True, random_state=1234)

print("Training and validating models using saved parameters...")
pred_train_df, stat_train, pred_test_df, stat_test, models = train_and_validate(
    X_train, Y_train, X_test, Y_test, best_params, kf
)

# 3. Save Results
os.makedirs(output_dir, exist_ok=True)

pd.DataFrame(stat_train).T.to_csv(os.path.join(output_dir, "mortality_sensitive_poa_in_statistics.csv"))
pred_train_df.to_csv(os.path.join(output_dir, "mortality_sensitive_poa_in_predictions.csv"))
pd.DataFrame(stat_test).T.to_csv(os.path.join(output_dir, "mortality_sensitive_poa_ex_statistics.csv"))
pred_test_df.to_csv(os.path.join(output_dir, "mortality_sensitive_poa_ex_predictions.csv"))

joblib.dump(models, os.path.join(output_dir, "mortality_sensitive_poa.joblib"))

print("All results and models have been saved.")