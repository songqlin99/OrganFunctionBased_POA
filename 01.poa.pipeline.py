import pandas as pd
import numpy as np
from sklearn.model_selection import RandomizedSearchCV, KFold, train_test_split
from sklearn.metrics import mean_squared_error, r2_score, mean_absolute_error
from sklearn.preprocessing import StandardScaler
from scipy.stats import uniform
from sklearn.svm import SVR
from tqdm import tqdm
import pickle
import joblib
import os
import argparse

# Function for metrics calculation
def calculate_metrics(y_true, y_pred):
    """
    Calculate common regression metrics.

    Parameters
    ----------
    y_true : array-like
        True target values.
    y_pred : array-like
        Predicted target values.

    Returns
    -------
    dict
        A dictionary containing MSE, RMSE, MAE, and R2 scores.
    """
    mse = mean_squared_error(y_true, y_pred)
    rmse = np.sqrt(mse)
    mae = mean_absolute_error(y_true, y_pred)
    r2 = r2_score(y_true, y_pred)
    return {"mse": mse, "rmse": rmse, "mae": mae, "r2": r2}


# Function for hyperparameter tuning
def return_params(x_df, y_df, kf, param_dist=None, n_iter=20, random_state=1234, n_jobs=40):
    """
    Perform hyperparameter tuning using RandomizedSearchCV.
    
    Parameters:
    - x_df: Feature data (DataFrame or ndarray)
    - y_df: Target data (DataFrame or ndarray)
    - kf: Cross-validation splitter (e.g., KFold)
    - param_dist: Hyperparameter search space (dict). If None, default values will be used.
    - n_iter: Number of iterations for random search (int)
    - random_state: Random seed (int)
    - n_jobs: Number of threads for parallel execution (int)
    
    Returns:
    - best_params_: Dictionary of the best hyperparameters
    """
    train_labels = y_df.values.flatten()
    train_input = x_df
    # Default hyperparameter search space
    if param_dist is None:
        param_dist = {
            'C': uniform(3, 20),  # Regularization parameter C
            'epsilon': uniform(0.1, 10)  # Tolerance for error margin
        }
    # Using SVM with RBF kernel
    model = SVR(max_iter=100000)
    # RandomizedSearchCV
    random_search = RandomizedSearchCV(
        model,
        param_distributions=param_dist,
        n_iter=n_iter,
        scoring='r2',
        cv=kf,
        random_state=random_state,
        verbose=0,
        n_jobs=n_jobs
    )
    random_search.fit(train_input, train_labels)
    print("Random search results:")
    print("Best params:", random_search.best_params_)
    print("Best score:", random_search.best_score_)
    return random_search.best_params_


def tune_parameters_for_columns(X, Y, kf, param_dist=None, n_iter=20, random_state=1234, n_jobs=4):
    """
    Tune hyperparameters for each column in the target dataset (Y).

    Parameters:
    - X: Feature data (DataFrame or ndarray)
    - Y: Target data (DataFrame or ndarray)
    - kf: Cross-validation splitter (e.g., KFold)
    - param_dist: Hyperparameter search space (dict). If None, default values will be used.
    - n_iter: Number of iterations for random search (int)
    - random_state: Random seed (int)
    - n_jobs: Number of threads for parallel execution (int)

    Returns:
    - selected_parameters: Dictionary of the best hyperparameters for each target column
    """
    selected_parameters = {}
    for column in tqdm(Y.columns, desc="Processing columns"):
        print(f"\nProcessing column: {column}")
        # Call return_params to tune parameters for the current column
        best_params = return_params(
            X, 
            Y[[column]], 
            kf, 
            param_dist=param_dist, 
            n_iter=n_iter, 
            random_state=random_state, 
            n_jobs=n_jobs
        )
        if best_params:
            selected_parameters[column] = best_params
            print(f"Selected parameters for {column}: {best_params}")
        else:
            print(f"Failed to tune parameters for {column}")
    return selected_parameters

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
output_dir = "./output"  # Directory to save the results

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

cols_to_scale = protdata.columns[0:]
scaler = StandardScaler()
protdata[cols_to_scale] = scaler.fit_transform(protdata[cols_to_scale])

eid_index = protdata.index.intersection(phenodata.index)
df_X = protdata.loc[eid_index]
df_Y = phenodata.loc[eid_index]

X_train, X_test, Y_train, Y_test = train_test_split(df_X, df_Y, test_size=0.2, random_state=42)

# 2. Hyperparameter Tuning
kf = KFold(n_splits=5, shuffle=True, random_state=1234)
selected_parameters = tune_parameters_for_columns(X_train, Y_train, kf)

# 3. Model Training and Validation
print("Training and validating models...")
pred_train_df, stat_train, pred_test_df, stat_test, models = train_and_validate(
    X_train, Y_train, X_test, Y_test, selected_parameters, kf
)

# 4. Save Results
os.makedirs(output_dir, exist_ok=True)

pd.DataFrame(stat_train).T.to_csv(os.path.join(output_dir, "in_statistics_svm.csv"))
pred_train_df.to_csv(os.path.join(output_dir, "in.predictions.svm.csv"))
pd.DataFrame(stat_test).T.to_csv(os.path.join(output_dir, "ex_statistics_svm.csv"))
pred_test_df.to_csv(os.path.join(output_dir, "ex_predictions_svm.csv"))

params_df = pd.DataFrame.from_dict(selected_parameters, orient="index")
params_df.to_csv(os.path.join(output_dir, "best_params.csv"))

joblib.dump(models, os.path.join(output_dir, "poa_svm_all.joblib"))
joblib.dump(selected_parameters, os.path.join(output_dir, "best_params.joblib"))
