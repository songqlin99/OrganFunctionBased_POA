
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

The main files and directory structure of the project are as follows:  
```plaintext
├── data/
│   ├── demo.phenobaData.csv          # Example phenotype data file
│   ├── demo.protData.1463.csv        # Example protein data file
│   ├── FeatureImportance_Body_shap.xlsx   # SHAP output demo for reduced models
├── 01.poa.pipeline.ipynb                  # Organ clock prediction model code
├── 02.shap_importance.ipynb                  # Code for calculating SHAP values
├── 03.reduced.model.r                     # Code for constructing simplified models based on SHAP values
├── requirements.python.txt                # Python dependency list
└── README.md                              # Project documentation
```


## 环境依赖 (Requirements)

运行本项目需要以下 Python 环境及依赖库：

- **Python Version**: 3.x  
- **依赖库**:
  ```plaintext
  pandas>=1.0.0
  numpy>=1.18.0
  scikit-learn>=0.24.0
  scipy>=1.4.0
  shap>=0.39.0
  tqdm>=4.60.0
  joblib>=1.0.0
  ```

运行本项目需要以下 R 环境及 R packages：

- **R Version**: 4.x  
- **依赖库**:
  ```plaintext
  readxl
  glmnet
  leaps
  caret
  data.table
  dplyr
  tidyr
  MASS
  plotrix
  ggplot2
  writexl
  ```

### 安装依赖

#### 安装 Python 依赖：
```bash
pip install -r requirements.python.txt
```

#### 安装 R 依赖：
在 R 中运行以下代码安装所有依赖：
```R
# 安装所需的 R 包
packages <- c("readxl", "glmnet", "leaps", "caret", "data.table", 
              "dplyr", "tidyr", "MASS", "plotrix", "ggplot2", "writexl")

# 检查并安装缺失的包
installed_packages <- rownames(installed.packages())
for (pkg in packages) {
  if (!(pkg %in% installed_packages)) {
    install.packages(pkg, dependencies = TRUE)
  }
}
```

## 快速开始 (Quick Start)
以下是使用本项目的快速入门指南：

### 1. 克隆项目
```bash
git clone https://github.com/your_username/your_repository.git
cd your_repository
```

### 2. 安装依赖
```bash
pip install -r requirements.txt
```

### 3. 加载示例数据
本项目提供了两个示例数据文件：
  - `data/example_data.csv`: 用于器官时钟预测的输入数据。
  - `data/simplified_model_data.csv`: 用于精简模型训练的数据。

### 4. 运行代码
- **器官时钟预测**：
  ```bash
  jupyter notebook organ_clock_predictor.ipynb
  ```
- **SHAP 值计算**：
  ```bash
  jupyter notebook shap_analysis.ipynb
  ```
- **精简模型重构**：
  ```bash
  jupyter notebook simplified_model.ipynb
  ```

---

## 示例数据说明 (Example Data)
### 示例数据文件
1. **`example_data.csv`**:
   - 用于器官时钟预测的原始输入数据。
   - 数据格式：
     | Feature1 | Feature2 | Feature3 | Target |
     |----------|----------|----------|--------|
     | 0.34     | 0.56     | 1.12     | 12.5   |
     | 0.67     | 0.89     | 0.45     | 10.2   |
   - **说明**：
     - `Feature1`、`Feature2` 等为输入特征。
     - `Target` 为真实的器官时钟值。

2. **`simplified_model_data.csv`**:
   - 用于训练精简模型的特征子集。
   - 数据格式与 `example_data.csv` 类似，但保留了重要特征。

### 加载示例数据
可以在代码中通过以下方式加载示例数据：
```python
import pandas as pd

# 加载原始数据
data = pd.read_csv('data/example_data.csv')

# 加载精简模型数据
simplified_data = pd.read_csv('data/simplified_model_data.csv')
```

---

## 使用指南 (Usage)
### 1. 器官时钟预测模型
- **输入数据要求**：
  - 数据格式：`csv` 文件或 `pandas.DataFrame`。
  - 必要特征：`Feature1`、`Feature2`、`Feature3`。
- **输出**：
  - 模型预测的器官时钟值。

### 2. SHAP 值计算
- **加载模型和数据**：
  ```python
  import shap
  from sklearn.ensemble import RandomForestRegressor

  # 加载训练好的模型
  model = RandomForestRegressor()
  model.fit(X_train, y_train)

  # 计算 SHAP 值
  explainer = shap.TreeExplainer(model)
  shap_values = explainer.shap_values(X_test)
  ```
- **生成可视化图**：
  ```python
  shap.summary_plot(shap_values, X_test)
  ```

### 3. 精简模型重构
- **步骤**：
  1. 使用 SHAP 值对特征进行排序。
  2. 选择贡献度较高的特征重新训练模型。
- **代码示例**：
  ```python
  # 根据 SHAP 值选择重要特征
  important_features = ['Feature1', 'Feature3']
  X_train_simplified = X_train[important_features]

  # 训练精简模型
  simplified_model = RandomForestRegressor()
  simplified_model.fit(X_train_simplified, y_train)
  ```

---

## 示例 (Examples)
### 1. SHAP 值可视化
以下是一个 SHAP 值全局特征重要性图的示例：
[SHAP Summary Plot](path/to/shap_summary_plot.png)

### 2. 精简模型性能对比
- **原始模型性能**：
  - 准确率：`0.95`，AUC：`0.98`。
- **精简模型性能**：
  - 准确率：`0.94`，AUC：`0.96`。

| Metric      | Original Model | Simplified Model |
|-------------|----------------|------------------|
| Accuracy    | 0.95           | 0.94             |
| AUC         | 0.98           | 0.96             |

---

## 常见问题 (FAQ)
### Q1: 示例数据是否可以替换为自定义数据？
- 是的，您可以将 `example_data.csv` 替换为自己的数据，但需要确保数据格式一致。

### Q2: 如何提高精简模型的性能？
- 尝试调整特征选择的阈值，保留更多特征。
- 调整模型的超参数，例如决策树的深度或学习率。

---

## 贡献指南 (Contributing)
欢迎贡献代码或提出建议：
1. Fork 本仓库。
2. 创建分支并提交修改：
   ```bash
   git checkout -b feature/your-feature-name
   git add .
   git commit -m "Add new feature"
   git push origin feature/your-feature-name
   ```
3. 发起 Pull Request。

---

## 许可证 (License)
本项目基于 [MIT License](LICENSE) 开源。

---

## 联系方式 (Contact)
- 作者：Your Name
- 邮箱：your_email@example.com
- GitHub: [your_username]
```

