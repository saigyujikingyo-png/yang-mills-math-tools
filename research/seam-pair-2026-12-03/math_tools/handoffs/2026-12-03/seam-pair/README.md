# 双臂 Haar 投影、两种移缝与近片多项式检验

2026 年 12 月 3 日。普通 SU(2) Wilson 圆。沿用 [face-polynomial](../face-polynomial/README.md) 的实标签和普通反射总量 D。下列各行独立使用，不相加。原规定物理族的晚阶正号未证。

|入口|能直接使用的结果|仍须支付|
|---|---|---|
|[双臂先投影](SANDWICH.md)|每半臂各插同一 P，\((1-c_2)/2-r_P\le\Lambda_P\le\sqrt{1-c_1^2}\)。实测上界方向零尾费。\(6^3\) 两片、\(\beta=2.299188,J=14\) 有 \(r_P\le.000607592083 B\)。|分子须实做两次投影，B 为原四次矩比的幂。普通未投影行不能借用。|
|[一倍与三倍移缝](SEAMS.md)|同一原分母的两处插入差 \(A_j\)，\(\Delta\ge(2\pi/3s^2)(\limsup|A_1+A_3/18|)^2\)。|先固定 q 细化、扩盒再增 q，三倍缝取 U 的三次幂。仍需各自缝权和真实下端。|
|[双列有界多项式](POLYNOMIAL.md)|单片三个位置、两个交叉项，标量递推生成逐点收缩。式 (11)–(13) 分开处理预测损失与直接验收。|无界阶上同一物理源、稠密性和支撑相总量。|
|[同时失明的反例](BLIND.md)|普通有限 Wilson 插入可保持整张位置 Gram，全部边缘缝差与单片矩阵事件同时为零。|允许依格变化的两内部片插入，不能当作固定物理局域源。|
|[新原场](DATA.md)|两批各 32 条外链、各 64 帧。一格处加长预热后，冷热分组的 \(H-H_{\rm binary}-D/20\) 单侧工作下端均正。|仅对这一个冻结二值事件。两格未检出。未控制热化系统误差。|

[复核范围和来源](AUDIT.md) · [第一批冻结](PLAN.md) · [第二批分组](STRATA.md) · [19 份输入](inputs.json) · [工具卡](card.json)

## 复算

从解包根目录运行。依赖 Python、NumPy、SciPy。附加检查用 GNU C++17 和 Lean 4.32.0。默认只读，编译和生成临时文件只在临时目录中进行。种子回放的逐字节比较依赖相容编译器、标准库和双精度环境。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-pair/check.py --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/seam-pair/check.py --replay --jobs 4
```
