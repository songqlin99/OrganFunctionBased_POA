import joblib
from joblib import load
import pandas as pd
import numpy as np
from sklearn.svm import SVR
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
import pickle
import shap
import multiprocessing
from tqdm import tqdm  #for python
from typing import Tuple, Any
import os
import random 

def compute_shap_values(args: Tuple[pd.Series, shap.KernelExplainer]) -> Tuple[Any, Any]:
    """
    Compute SHAP values for a single sample.
    """
    sample, explainer = args
    sample_reshaped = sample.values.reshape(1, -1)
    try:
        shap_values = explainer.shap_values(sample_reshaped)
        return shap_values, sample.name
    except Exception as e:
        print(f"Error computing SHAP values for sample {sample.name}: {e}")
        return None, sample.name
    

def save_object(obj, filename):
    """
    Save a Python object to a file using pickle.
    """
    with open(filename, 'wb') as f:
        pickle.dump(obj, f)
        
def compute_and_save_shap_values(model, X_data, model_name, num_cores=60, 
                                 num_background_samples=200, 
                                 background_method='sample', 
                                 sample_size=40,
                                 random_seed=None,
                                 output_dir="./output"):
    """
    Compute SHAP values and save both SHAP values and SHAP explainer.
    """
    print(f"[INFO] Starting SHAP computation for model: {model_name}")
    # Step 1: Set random seed (if provided)
    if random_seed is not None:
        random.seed(random_seed)
        np.random.seed(random_seed)
        print(f"[INFO] Random seed set to {random_seed}") 
    # Step 2: Prepare dynamic background samples
    print("[INFO] Preparing background samples...")
    if background_method == 'auto':
        # Automatically choose the background generation method
        if len(X_data) <= 5000:
            background_method = 'sample'
        else:
            background_method = 'kmeans'
    if background_method == 'kmeans':
        # Dynamically adjust the sample size for K-Means clustering
        if len(X_data) <= 5000:
            reduced_sample_size = len(X_data)  # Use the entire dataset if it has 5000 samples or fewer
        elif len(X_data) <= 50000:
            reduced_sample_size = int(len(X_data) * 0.1)  # Use 10% of the dataset if it has between 5000 and 50000 samples
        else:
            reduced_sample_size = 5000  # Limit to a maximum of 5000 samples for large datasets
        print(f"[INFO] Using {reduced_sample_size} samples for K-Means clustering.")
        print(f"[INFO] Number of background samples: {num_background_samples}")
        # Randomly sample a subset of the data to reduce the computational cost of K-Means
        reduced_data = shap.sample(X_data, reduced_sample_size, random_state=random_seed)        
        try:
            background = shap.kmeans(reduced_data, num_background_samples)
        except Exception as e:
            print(f"[ERROR] K-Means clustering failed: {e}")
            print("[INFO] Falling back to random sampling...")
            background = shap.sample(X_data, num_background_samples, random_state=random_seed)
    elif background_method == 'sample':
        # Randomly sample the background data directly
        print(f"[INFO] Using random sampling for background generation.")
        print(f"[INFO] Number of background samples: {num_background_samples}")
        background = shap.sample(X_data, num_background_samples, random_state=random_seed)
    else:
        raise ValueError("Invalid background_method. Choose 'sample', 'kmeans', or 'auto'.")
    print("[INFO] Background samples prepared.")
    # Step 3: Create SHAP explainer
    print("[INFO] Creating SHAP explainer...")
    explainer = shap.KernelExplainer(model.predict, background)
    print("[INFO] SHAP explainer created.")
    # Step 4: Randomly sample target data
    print(f"[INFO] Randomly sampling {sample_size} target samples for SHAP computation...")
    random_sample = X_data.sample(n=sample_size, random_state=random_seed)
    print(f"[INFO] Sampled {len(random_sample)} target samples.")
    # Step 5: Compute SHAP values in parallel
    print("[INFO] Starting parallel SHAP value computation...")
    with multiprocessing.Pool(processes=num_cores) as pool:
        results = list(tqdm(
            pool.imap(compute_shap_values,[(random_sample.iloc[i], explainer) for i in range(len(random_sample))],chunksize=2),
            total=len(random_sample),
            desc="Computing SHAP values"
        ))
    print("[INFO] SHAP value computation completed.")
    # Step 6: Filter valid results
    print("[INFO] Filtering valid SHAP results...")
    valid_results = [r for r in results if r[0] is not None]
    shap_values = [r[0] for r in valid_results]
    print(f"[INFO] Obtained SHAP values for {len(shap_values)} valid samples.")
    # Step 7: Save SHAP explainer and values
    print("[INFO] Saving SHAP explainer and values...")
    shap_output = {'explainer': explainer, 'shap_values': shap_values}
    output_file = f"{output_dir}/{model_name}_shap_data.pkl"
    save_object(shap_output, output_file)
    print(f"[INFO] SHAP explainer and values saved to {output_file}.")
    # Step 8: Compute feature importance
    print("[INFO] Computing feature importance based on SHAP values...")
    shap_values_np = np.array(shap_values)
    shap_values_abs_mean_per_feature = np.mean(np.abs(shap_values_np), axis=0)
    if len(shap_values_abs_mean_per_feature.shape) != 1:
        shap_values_abs_mean_per_feature = shap_values_abs_mean_per_feature.flatten()
    feature_names = list(X_data.columns)
    #shap_values_abs_mean_per_feature = np.mean(np.abs(shap_values), axis=0)
    result = pd.DataFrame({
        'feature_names': X_data.columns,
        'shap_abs_mean': shap_values_abs_mean_per_feature
    }).sort_values(by='shap_abs_mean', ascending=False).reset_index(drop=True)
    print("[INFO] Feature importance computation completed.")
    print("[INFO] SHAP computation process completed successfully.")
    return result

if __name__ == '__main__':
    # Load pre-trained model
    model = load("./data/Body_POA.joblib")
    # Load and preprocess data
    protdata = pd.read_csv('./data/demo.protData.csv', encoding='utf-8', index_col='eid')
    scaler = StandardScaler()
    protdata[protdata.columns] = scaler.fit_transform(protdata)
    # Split data
    X_train, X_test = train_test_split(protdata, test_size=0.2, random_state=42)
    # Compute SHAP values, take body for example
    output_dir = './output/SHAP.Calculation'
    os.makedirs(output_dir, exist_ok=True)
    model_name = "Body"
    shap_data = compute_and_save_shap_values(
        model, X_train, model_name,
        num_cores=20,
        num_background_samples=12,
        background_method='sample',
        sample_size=3,
        random_seed=1234,  
        output_dir=output_dir)
    # Save feature importance
    output_filename = f"{output_dir}/{model_name}_feature_importance.xlsx"    
    shap_data.to_excel(output_filename, index=False)
    