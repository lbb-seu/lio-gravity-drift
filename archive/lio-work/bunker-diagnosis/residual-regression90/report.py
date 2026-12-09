import json,pathlib,csv,math
O=pathlib.Path(__file__).parent;j=json.loads((O/'analysis.json').read_text());lines=[]
def say(s=''):
 if lines and not (s.startswith('|') and lines[-1].startswith('|')):lines.append('')
 lines.append(s)
say('# 90个固定10秒窗：Y陀螺残差回归（只读）')
say('FAST残差以非零常量为主，偏航与高频加速度平方只解释部分变化；纵向加速度未提供稳定解释。低速两窗不能统一称为“停车归零”。DLIO早窗接近零、晚窗仍有正残差，说明结论依赖算法自身bg。不能由本次相关认定硬件机理或修改标定。')
say('## 固定协议与覆盖')
say(f"沿用ground-vibration原90窗、原low<=0.5m/s、moving>=2m/s标签（2 low/88 moving），不按显著性删窗。原0–10s窗在状态可用后仅覆盖{j['protocol']['shared_start_offset_s']:.6f}–10s；所有raw/bg/KISS与纵向a在完全相同边界积分。它保留在CSV并标partial，主回归89完整窗排除该覆盖不足窗；另报告90窗含partial敏感性。此处首起点与stage3的901秒共同起点一致；末端仅使用原窗至900s。partial窗HF指标在同覆盖重算，原90窗HF也另存，速度标签仍沿用原10s。")
say('每10s内分0.5或1s，在真实端点SO3插值，以每小段log(RaᵀRb)之和除实际总dt作为KISS参考；raw与bg使用分段线性原函数积分。绝不直接用10s SO3 log替代body积分。小段仍有非交换近似，0.5/1s结果全部保留。LiDAR/IMU旋转I仍是未metadata验证假设；KISS为纯LiDAR参考，非姿态GT。FAST bg与扫描末TUM配对；DLIO bg elapsed以首cloud header1784535039.0004845为原点，沿用前报告的异步/打印量化限制。')
say('主偏航变量为KISS小段body Z参考；敏感性使用raw Z减首3秒均值。HF变量为>=10Hz加速度向量RMS平方，单位m²/s⁴，FFT与采样限制沿用ground-vibration。纵向a来自既有RTK位置±1s固定二次OLS得到ENU v、a，取水平v·a/|v|再在同覆盖积分；不叫IMU X加速度。低速航向不定义，沿轨迹a在低速方向不稳，只作诊断。')
say('## 两低速窗与行驶分布（0.5s参考；rad/s）')
say('|算法|原offset|实际时长s|raw Y|bg Y|KISS Y|residual Y|KISS Z|');say('|---|---:|---:|---:|---:|---:|---:|---:|')
for alg,st in j['statistics'].items():
 if alg=='dlio':
  say('|算法|原offset|实际时长s|raw Y|bg Y|KISS Y|residual Y|KISS Z|');say('|---|---:|---:|---:|---:|---:|---:|---:|')
 for r in st['low']:say(f"|{alg}|{r['offset_s']}|{r['duration_s']:.6f}|{r['raw_y']:.9f}|{r['bg_y']:.9f}|{r['kiss_y']:.9f}|{r['residual_y']:.9f}|{r['yaw_kiss']:.9f}|")
 q=st['moving_residual_quantiles'];aq=st['moving_abs_residual_quantiles'];say(f"\n{alg} 88行驶窗残差median={q[2]:.7f}、IQR=[{q[1]:.7f},{q[3]:.7f}]；|残差|median={aq[1]:.7f}、IQR=[{aq[0]:.7f},{aq[2]:.7f}]。前/后半median={st['first_half_residual_median']:.7f}/{st['second_half_residual_median']:.7f}。")
say('早低速窗存在KISS Z旋转，不能用低平移速度推断零旋转。两窗相隔约890s，bias/温漂、状态反馈与运行阶段共同变化；仅2对88严重不平衡，不给低速组统计显著性，也不以事后阈值定义“近零”。可直接用表中幅值与行驶IQR判断接近程度。')
say('## 89完整窗主回归（0.5s参考）')
say('OLS带截距，predictors先按全拟合样本标准化，再还原原单位系数；截距为predictors=0外推值，非真bias。所有模型constant、三个单变量、完整模型均报告；无stepwise选择。前450s训练、后450s检验，holdout标准化/系数仅由训练集估计。块bootstrap固定500次、3相邻窗(30s)，探索性percentile区间并非严谨因果置信区间。')
say('|算法/模型|截距|原单位系数 yaw, HF², along a（按模型列顺序）|R²/调整R²|后半RMSE|');say('|---|---:|---|---|---:|')
for m in j['models']:
 if m['width_s']==.5 and not m['include_partial'] and ('yaw_raw_init' not in m['features']) and (m['features'] or m['algorithm']):
  # constant and non-yaw models are duplicated across yaw sensitivity; write once.
  if not any(x in m['features'] for x in ['yaw_kiss']) and m in []:continue
  key=(m['algorithm'],tuple(m['features']))
  if key in globals().setdefault('seen',set()):continue
  seen.add(key);say(f"|{m['algorithm']} {'+'.join(m['features']) or 'constant'}|{m['intercept_radps']:.7g}|{', '.join(f'{v:.7g}'for v in m['coef_original'])}|{m['R2']:.4f}/{m['adjusted_R2']:.4f}|{m['holdout_rmse_radps']:.7g}|")
say('完整模型的三predictor相关、VIF、标准化条件数、秩、原单位/每SD系数与bootstrap上下界全部存analysis.json；相关矩阵约yaw-HF²=.013、yaw-a=-.067、HF²-a=.018，VIF约1.00、condition1.073，本组线性设计未出现严重共线（预定VIF>5提示）。这不排除遗漏的速度/路况/转弯与滤波状态混淆。原ground-vibration速度对HF RMS r=.5443；平方特征与速度相关矩阵存analysis.json的speed_predictor_correlation。')
say('完整模型30s块bootstrap探索95%区间（截距/yaw/HF²/a，原单位）：')
for m in j['models']:
 if m['width_s']==.5 and not m['include_partial'] and m['features']==['yaw_kiss','hf_acc2','along_acc']:say(m['algorithm']+': '+str(m['exploratory_block30s_bootstrap_percentile95']))
say('## 敏感性与机理判读')
say('|算法|参考宽s|包含partial|yaw变量|R²|holdout RMSE|yaw系数|HF²系数|a系数|');say('|---|---:|---|---|---:|---:|---:|---:|---:|')
for m in j['models']:
 if len(m['features'])==3:say(f"|{m['algorithm']}|{m['width_s']}|{m['include_partial']}|{m['features'][0]}|{m['R2']:.4f}|{m['holdout_rmse_radps']:.7f}|"+'|'.join(f'{v:.7f}'for v in m['coef_original'])+'|')
say('针对三种机理：FAST偏航泄漏有弱描述性支持（完整模型yaw约.00257 rad/rad，atan约.147°仅是小角泄漏量级）；振动整流仅弱相关支持（HF²斜率负，但DLIO及holdout改善有限）；纵向g敏感性当前证据最弱。不能把此排序升级为因果排名：bg估计、运动误差与反馈本就耦合，共用KISS参考也混入误差。yaw系数不等于真实外参，不与静态地面法向1.55°直接等号；HF²回归不证明振动整流；along a回归不证明工厂g敏感性。所有bootstrap区间详JSON，不能只挑单个显著系数。')
say('![残差与HF平方](regression.png)')
say('## 验证与复算')
say('`docker exec -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 lio-lab python3 /workspace/work/bunker-diagnosis/residual-regression90/analyze.py` 后在主机运行本report.py。无需新增依赖；仅缓存轻量计算，未读bag/提取RTK/运行算法/改参数/results。输入finite、时间严格递增、合成已知回归系数恢复及SO3符号断言通过；所有读源SHA256在执行前后相等。脚本仅写本目录。未取得姿态GT、真实安装外参或温度记录，不做硬件归因。全项目docs/start/diff检查由父任务统一执行。')
(O/'REPORT.md').write_text('\n'.join(lines)+'\n')
# Flatten all fixed model results into reviewable CSV, retain JSON nested diagnostics.
with (O/'models.csv').open('w') as h:
 cols=['algorithm','width_s','include_partial','N','features','intercept_radps','coef_original','coef_per_predictor_sd','R2','adjusted_R2','holdout_rmse_radps','holdout_constant_train_rmse_radps','standardized_condition','VIF','exploratory_block30s_bootstrap_percentile95'];w=csv.DictWriter(h,cols);w.writeheader();w.writerows({k:m[k]for k in cols}for m in j['models'])
