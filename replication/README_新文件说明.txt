================================================================================
PS type 项目代码重组说明
================================================================================

本项目已按照模块化原则重新组织，包含以下4个核心文件：

1. PS_Functions.R (462行)
   - 核心函数库，包含所有基础分析函数
   - 函数列表：
     * GenerateData: 生成模拟数据
     * EstimateEffects: 效应估计（固定3个协变量X1, X2, X3）
     * EstimateEffects_flex: 灵活版本效应估计（支持任意协变量）
     * CalculateBootstrapCI: Bootstrap置信区间计算
   - 依赖包：tidyverse, MatchIt, optmatch, foreach
   - 无示例代码，纯函数定义

2. PS_Sensitivity_Functions.R (323行)
   - 敏感分析函数库
   - 函数列表：
     * TippingPointAnalysis: Tipping Point敏感分析
     * PlotTippingPoint: 绘制敏感分析热力图
   - 依赖：PS_Functions.R（自动加载）
   - 依赖包：tidyverse, MatchIt, optmatch, foreach, ggplot2, doSNOW, parallel
   - 无示例代码，纯函数定义

3. Simulation_Analysis.R
   - Principal type 模拟分析脚本
   - 功能：
     * 使用 WeightingS 和 DRest 两种估计量
     * 计算 Hájek/EIF sandwich 解析 CI
     * 重复 10,000 次，每次样本量 100
     * 输出模拟结果、CI 汇总和密度图到 output/
   - 依赖：PS_Functions.R

4. OPT_Analysis.R
   - OPT 数据 principal type 分析脚本
   - 功能：
     * 加载和预处理 OPT 数据
     * 计算 Naive estimator
     * 仅计算 WeightingS 和 DRest
     * 使用 Hájek/EIF sandwich 解析 CI
     * 进行 Tipping Point 敏感分析并绘制热力图
   - 依赖：PS_Functions.R, PS_Sensitivity_Functions.R
   - 所有输出保存到 output/ 目录

5. OPT数据分析.r
   - OPT 数据综合演示脚本
   - principal type 部分与 OPT_Analysis.R 对齐：仅 WeightingS 和 DRest，使用解析 CI
   - 另含 principal stratification 比较分析（该部分不在本次对齐范围内）
   - 依赖：PS_Functions.R, PSor, SuperLearner

================================================================================
使用方法
================================================================================

方法1：运行模拟数据分析
  source("Simulation_Analysis.R", encoding = "UTF-8")

方法2：运行OPT数据分析
  source("OPT_Analysis.R", encoding = "UTF-8")

方法3：在自己的脚本中使用函数
  source("PS_Functions.R", encoding = "UTF-8")

方法4：使用敏感分析功能
  source("PS_Sensitivity_Functions.R", encoding = "UTF-8")

================================================================================
文件依赖关系
================================================================================

PS_Functions.R (基础层)
    ↑
    |
PS_Sensitivity_Functions.R (敏感分析层)
    ↑                    ↑
    |                    |
Simulation_Analysis.R   OPT_Analysis.R   OPT数据分析.r (应用层)

================================================================================
创建日期：2026-03-11
================================================================================
