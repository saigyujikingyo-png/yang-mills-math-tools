# 第 314 轮　同谱取样和纵动量的高斯尾

2026-12-30。接 [#313](math_tools/handoffs/2026-12-15/physical-plateau313/README.md)。在 \(x\) 作热时间、\((T,y,z)\) 作空间的同一张谱上，\(P=2\pi k/T\) 为沿长边的真实动量。**将原来的幂尾改成了指数尾，且不必预设截面能量与动量逐根成比例。** 对每个固定小速度 \(v>0\)，\(|k|\ge vT^2\) 只占指数小的热权。这排除 [#309](math_tools/handoffs/2026-12-15/physical-velocities309/Signal.md) 在实际筛选律上靠较多高速根规避小偏置检验的分支。它没有排除这些根的存在。

## 物理输入与顺序

沿 [A277.1–9](math_tools/handoffs/2026-12-15/physical-peakrelay277/README.md)、[#290](math_tools/handoffs/2026-12-15/physical-relay290/INPUT.md)、[#307](math_tools/handoffs/2026-12-15/physical-axialband307/Short.md) 和 [N1–14](math_tools/handoffs/2026-12-15/physical-plateau313/Angle.md) 的同史前件。四维各向同性纯基本表示 \(SU(2)\) 原 Wilson，正边概率 Haar，反边取逆，每正向面权 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\) 一次。保留真实时间键、完整 Gauss 迹、通量与真整数重数、共同四体积减法、相容整步及指定支撑相。先固定每批有限物理布局、分母及精度，原提取内充分晚外盒、该外盒内充分细格，其后才升物理层。普通全尾 S1 的 \(X_jJ_j=O(1)\)、A277.2 及 A277.5 用于从 A277.4 堆积反设取得目标峰。按 [#302 (13)](math_tools/handoffs/2026-12-15/physical-peakturn302/Heat.md) 先定充分大 \(m\)，取任意晚下穿峰，末了才可逐 \(m\) 取对角。下文没有从物理提取外另加一张极限谱。

更一般的尾界仅需 N1–14、B2–7 所列的普通及斜口实表、标记相容和压强控制，三根短边在预定正紧段、\(\log(2+h_n)\le C_*T\)。令 \(p_x(i)=e^{x\mu_i}/Z(T,x)\)。下穿峰另有 \(T\sim mL,\ L=\log X,\ h_n=X+O(1),\,y=z=1\)。所有编号在各自文件中使用。

## 结果与核查路径

1. [G1–10](math_tools/handoffs/2026-12-15/physical-farangle314/Grid.md) 的同谱取样给
   \[
    p_x(|k|\ge K)\le C\exp[-c\min(K^2/T^3,T)] .
   \]
   [独立核查](math_tools/handoffs/2026-12-15/physical-farangle314/GridAudit.md) 重推变面积解析盘、虚轴驻点和高频积分。[另一种取样证明](math_tools/handoffs/2026-12-15/physical-farangle314/Residue.md) 用定向留数。取样必须让斜时间与斜空间同时变动，才能在整段用同一张普通谱。对过渡频带只作三阶近似会丢掉指数精度。
2. [B1–18](math_tools/handoffs/2026-12-15/physical-farangle314/Angle.md) 给 \(E\min(k^2,e^{2aT})\le CT^3\)。[核查](math_tools/handoffs/2026-12-15/physical-farangle314/Review.md) 和 [两个真矩形 C1–5](math_tools/handoffs/2026-12-15/physical-farangle314/Cut.md) 给未截断 \(E k^2\le CT^6\)。合用得全部固定 \(0<p<2\) 有 \(E|k|^p\le C_p T^{3p/2}\)。[两种收缩次序](math_tools/handoffs/2026-12-15/physical-farangle314/Squares.md) 和[开边插入](math_tools/handoffs/2026-12-15/physical-farangle314/OPEN.md) 保留余边的真实矩阵指标。C6 的标量反查说明仅靠列出的插值和局部比较仍可能损失三次幂。B14 是完整 \(T^3\) 的充分条件，在峰心尚未核实。
3. [R1–16](math_tools/handoffs/2026-12-15/physical-farangle314/Window.md) 在同一原峰的双横零、负带、带限能量报告等口径上，扩大有理角分母，排掉 #309 旧有界临界偏置选项。在 S28 的 \(R\) 层级和半宽 \(H\) 外窗中，每个 \(Q\le cT\) 的每个余类均有至少 \(cTH/Q\) 个不同纵整数，各自带双横零和小能窗原计重下界 \(X^{1+B_n}e^{c_mR}\)。**共用的是外窗，小窗可依赖整数。** 原峰三维整数的 Shannon 熵至多 \((5/4)\log T+O_m(1)\)。
4. [J1–6](math_tools/handoffs/2026-12-15/physical-farangle314/Pressure.md) 把偏置同时作用于 \(P\) 和 \(\mu\)，给每个余类的截断归一对数矩。所有局部一致极限沿方向 \((1,a)\)、\(|a|\le b_0\) 严格凸。至多 \(o(\log T)\) 个速度不能以多项式分辨率和指数小误差覆盖。给定带限报告后仍有版本。[四次相位对照](math_tools/handoffs/2026-12-15/physical-farangle314/Test.md) 表明仅凭节点、非负和尾界，严格凸仍容许极限曲率在零点消失。不得据此推出每点速度方差的统一下端。

## 反向边界与复算

这些结论保留“堆积迫使谱出现怎样的分布”的方向，尚无原场证明该分布不可能。未排紧致 \(U(1)\) 或三色 Maxwell。固定 \(Y\) 时沿纵向 \(x\to\infty\) 的 \(2\pi/x\) 与方盒 \(x=Y\) 的 \(Y E=2\pi\) 分开。未给 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形窗口以外的强制输入，也未给避开有限物理盒 \(Z_c=1/T_c\) 的 3D Ising 临界点的 \(Y e_*\ge32\)。底库保持只读，未作质量隙结论。

在项目根运行 `OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-farangle314/check.py --lean`。六份标准库脚本均可独立复算。不加 `--lean` 时不需本机 Lean 缓存。含 8,281 个铺砌、729 个各向同性张量、2,436 个精确两列相位变化、972 个频率采样、405 个驻点和 84 个四次模型检查。Lean 4.32 核 34 条实标量式，仅允许三项标准公理。没有把无限维谱实现、取样、极限或物理前件称为机证。未开生产链。

本轮按 [项目流程](math_tools/RESEARCH_CYCLE.md) 重读公开源。OpenAI 数学库在[固定提交](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)核对，项目已登记的公开方法没有发现须改写本轮前件的变动。推导不使用外部未验证的质量隙主张。
