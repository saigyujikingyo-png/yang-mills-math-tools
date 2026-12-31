# 第 320 轮　短圆真实整数尾、全实角下端及有限根表的符号检验

2026-12-31。承接 [#319](math_tools/handoffs/2026-12-15/physical-coldgap319/README.md)。在 [#277 A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md) 的普通 S1 无界支反设、同史整重数实表、[真标记](math_tools/handoffs/2026-12-15/physical-rootmarks308/Transfer.md)、[#314 解析输入](math_tools/handoffs/2026-12-15/physical-farangle314/Grid.md) 和 [#318 联合律](math_tools/handoffs/2026-12-15/physical-peaklaw318/Below.md) 下作条件推导。对象为原四维各向同性基本表示 \(SU(2)\) Wilson 圆，实际时间键和全 Gauss 迹保留。每层先固定有限菜单，取相容格的加细与原扩盒限序，随后才让层号增长。每个 \(m\) 先取充分大后固定。未建立反设在真场必然发生。

## 核心进展

以 \(Y\) 为伸长轴，\(T\) 为末下穿热时，\(x=1+v/T\) 作短热时。\(a=P(\infty,1,1,1)\to1/m>0,\ \Delta=a-P(\infty,\infty,1,1)\ge0,\ \log h=aT+O_m(1)\)。\(\mu_i\) 用共同减法，\(k_i\) 为沿 \(Y\) 真整数。任意预设正紧倍长段 \(Y/T\)、有界实 \(v\) 上一致有

\[
 e^{-aY}\sum_{|k_i|\ge K}e^{x\mu_i}\le C e^{-c\min(K^2/Y^3,Y)}\quad(K>0),
\]
\[
 G_\theta=e^{-aY}\left(\sum_i e^{x\mu_i+2\pi i k_i\theta}-h\right)
 \ge-Ce^{-cY},\qquad
 \sup_{Y\,{\rm dist}(\theta,\mathbb Z)\ge1+\epsilon}|G_\theta|
 \le C_\epsilon e^{-c_\epsilon\Delta Y}.
\]

后一上端需固定 \(\epsilon>0\)。\(\Delta Y\) 有界时它仅为常数界。首个尾界与实角下端无此损失。即使 \(Y/T<1\) 使 \(h e^{-aY}\) 指数大，误差中仍没有这一乘子。下端还允许一根短空间轴同时加任意实缝。这里扣去标量 \(h\)；用固定宽度零标记窗整批删根时仍需另付计数与热权误差。

## 证明路线与复核

1. [Subarc](math_tools/handoffs/2026-12-15/physical-subarc320/Subarc.md) 在一根旁观轴插长周期的半移。两个角色行相减只读负号，在复盘里控制混叠。[Full F1](math_tools/handoffs/2026-12-15/physical-subarc320/Full.md) 用缩短的旁观热时付多项式系数，恢复长边截顶。[Audit](math_tools/handoffs/2026-12-15/physical-subarc320/Audit.md) 核对重切、共同复盘、Schur 压缩和非整数取样。
2. [Arc](math_tools/handoffs/2026-12-15/physical-subarc320/Arc.md) 用平移后的网处理小分母邻域，[Verify](math_tools/handoffs/2026-12-15/physical-subarc320/Verify.md) 给直接取整和共同端点指数。频率很低的零邻域保留原界限。
3. [Double](math_tools/handoffs/2026-12-15/physical-subarc320/Double.md) 用两次平移与单个二次多项式给实轴下端及旁观热谱余类。[Sign](math_tools/handoffs/2026-12-15/physical-subarc320/Sign.md) 用另一组系数独核两角和热时偏置的正二次型。扣平台只经过真实角色行。
4. [SignConsequences N1–5](math_tools/handoffs/2026-12-15/physical-subarc320/SignConsequences.md) 使任意正时长的实频读数都非负。最大实部处的非实频率必须少于同高实根重数。可用多项式对数导数逐阶找违反者，不用追踪代数根。排除 [#318 C8](math_tools/handoffs/2026-12-15/physical-peaklaw318/ColdLaw.md) 原参数，仍留改系数后的内层共轭对。

## 边界与复算

本轮削掉短圆的实频负值分支。未排除全零三维动量的近零堆积，也未证明 \(X_nJ_n=O(1), b_n\to0\) 或单尺度 32。证明使用同史反设下的热表约束，未从 \(SU(2)\) 动力学中分离紧致 \(U(1)\) 或三色 Maxwell。纵模 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(Y E=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 给零。未排 Banks–Zaks、热边界 \(\mathcal N=4\) 共形情形及有限物理盒 \(Z_c=1/T_c\) 的三维 Ising 临界性。没有用辅助扩散时间替代物理时间。未推出指定相质量隙。

从本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py`，或在具备冻结工具链和数学库的完整树中加 `--lean`。七个有限复算脚本及 [27 条标量声明](math_tools/handoffs/2026-12-15/physical-subarc320/Audit.lean) 分别检验算术步骤，不覆盖全部解析推导。没有新增生产链。沿用 [#316](math_tools/handoffs/2026-12-15/physical-shearroot316/README.md) 当日外源筛查，本轮无新增外部定理。历轮相对链接按同一工作树解析，独立压缩包仅带本轮正文和复算。
