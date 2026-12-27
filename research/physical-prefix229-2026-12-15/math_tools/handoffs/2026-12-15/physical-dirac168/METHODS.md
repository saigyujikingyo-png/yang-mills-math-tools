# 有限试验口径与反查

## 原律、训练与留出

在四维正边上用单位四元数，\(t_p=\operatorname{Re}P_p\) 是半迹。原律正比于 \(\exp(\beta\sum_p t_p)\) 乘概率 Haar。采用 [SC2](../physical-scales159/README.md) 的四色原则，每轮一遍逐色热浴加两遍逐色过松弛。六钉和为 \(s\)，\(h=\beta|s|\)。给定余边后沿 \(s\) 轴的投影 \(a\) 密度正比于 \(\sqrt{1-a^2}\exp(ha)\)。当 \(h\ge1\)，提议 \(2h(1-a)\sim\chi^2_3\)，在区间内按 \(\sqrt{(1+a)/2}\) 接受，横向为独立均匀二球。小 \(h\) 用 Haar 拒绝采样。过松弛是对轴反射。主链以 \(j=0,\ldots,15\) 编号，偶数冷启动，奇数独立 Haar。热化 256 轮，之后间隔 4 轮取 128 次。种子和实现在 [sample.cpp](sample.cpp)、[wilson.hpp](wilson.hpp)。改写了项目内 2026-12-16 空间 APE 实验的四元数和拒绝采样，未沿用其数据。

全格特征 \(F\) 分空间面与含第零轴的面，各有 \(1\times1\) 半迹及其平方、\(1\times2,2\times2,1\times3\) 半迹。长宽不同时取两个方向，按全格和除以相应圈数平方根。\(Y\) 只取两片空间圈和，使用同一缩放，见 [loops.hpp](loops.hpp)。设 \(G=\mathrm{Cov}(F),\ W=\mathrm{Cov}(Y),\ J=\mathrm{Cov}(Y,F),\ A=E[(dF)^\top dF]/\beta\)，其中 \(dF\) 按列堆。每次取一个盒的前八链。训练为
\[
 c=\arg\min_{c^\top G c=1}c^\top(L^2A+G-J^\top W^{-1}J)c,
 \qquad a=W^{-1}Jc,\qquad h=A^{-1}Gc .
\]
中心化试探标量为 \(f=c^\top F-\text{均值}\)，逆像试量 \(g=h^\top F\)。固定可见预测 \(a^\top(Y-E_{\rm tr}Y)+c^\top E_{\rm tr}F\) 预测未中心化的 \(c^\top F\)。\(R_+\) 取残差均方除以 \(s=\operatorname{Var}(c^\top F)\)。下量用两片空间边原值不动，余边逐色真条件重抽，次序 \(0123210\) 重复两遍得 \(U'\)。这只是独立扰动，主链仍从原场继续。核 \(Q\) 正半定、自伴且固定一切 \(Y\) 及整片信息，故
\[
 R_- =\frac{E(f(U')-f(U))^2}{2s}=\frac{\langle f,(I-Q)f\rangle}s
 \le R\le R_+ .
\]
这里 \(R=\|(I-\Pi_{\mathcal S})f\|^2/s\)，没有假定两遍已混合。估计时后三者只用后八链，包括 \(s\)。训练删一链再拟合的验证 \(D+R_+\) 范围宽度最多约 0.94。冷减热的验证面均值最大差约 \(3.6\cdot10^{-4}\)，验证 \(D+R_+\) 最大差约 14.24。分链误差无法排除共同热化偏差、拓扑冻结、小样本比值偏差及选基误差。

## 式 (58) 的导数和独立核验

令 \(t_e=\sum_{p\ni e}t_p/6\)，取 \(v=\operatorname{clip}((t_e-.35)/.5,0,1),\ \chi_e=v^2(3-2v)\)。这是一个事先指定的局部 \(C^1\) 乘子。它未实现 SU9–15 的双套锚。完整十维试探窗用 \(1\le L^2 H_0^{\rm Ritz}\le10^4\) 可覆盖，原固定 \([a,b]\) 的 \(Z_*H_0\) 正窗没有被测到。\(X\) 未从这些方格估出。

若 \(R_i\) 把第 \(i\) 次链扰动搬到圈基点，正边用先前乘积的伴随，逆边用包含该逆边在内的乘积伴随再取负。设 \(P=t+F_\mathrm{im}\)。沿球测地线代入 \(\prod_i\exp(R_i v_i)P\) 并展开，\(t\) 的梯度和 Hessian 块为
\[
  d_it=-R_i^\top F_\mathrm{im},\qquad
  (\nabla^2 t)_{ij}=R_i^\top[-t I+\operatorname{sgn}(j-i)
          (F_\mathrm{im}\times\cdot)]R_j .
\]
同一根有多次出现便累加，平方项按链式法则另加两倍梯度外积。由 \(S=\sum_p(1-t_p)\)，负 Hessian 的两项恰给 (58) 的 \(+\operatorname{Re}P\ C\cdot C\) 及 \(+\operatorname{Im}P\cdot J\)，后者每对 \(i<j\) 是两交叉叉乘之和，已含极化的二分之一。原符号的独立检查是改变邻边后直接差分六钉力。

[ledger.cpp](ledger.cpp) 每场均匀有放回抽 48 个输出根，每方向 12 个。所有同圈输入根与三个色方向都求和。\(A_{1a}=E\sum_{e,k}\chi_e\nabla^2_{ek}g:\nabla^2_{ek}f/\beta\)，\(A_{1b}=E\sum_{e,k}\nabla_ef\cdot[(\nabla^2_{ek}g)\nabla_k\chi_e]/\beta\)。\(A_3,A_4\) 按上述两块乘 \(\nabla g\) 后与 \(\chi_e\nabla_e f\) 收缩。所有项再除以验证方差。强式用
\[
 \nabla H_0g=\beta^{-1}\nabla(-\Delta g)
      +\nabla^2g\,\nabla S+\nabla^2 S\,\nabla g .
\]
无重复边的 \(k\) 步圈有 \(-\Delta t=3kt\)，\(-\Delta(t^2)=k(8t^2-2)\)。\(\sum A=E\langle\nabla H_0g,\chi\nabla f\rangle/s\) 是总体分部公式，只有逆拟合残差的配对消失时才等于 \(E\langle\nabla f,\chi\nabla f\rangle/s\)。拟合的 \(\|H_0g-f\|/\sqrt s\) 约 1.17–1.76。比值 \(\|\nabla(H_0g-f)\|/\|\nabla f\|\) 约 2.16–4.49。

**精确逆对照。** 取每场上述前 16 个输出根，\(g=\sum_p t_p/\sqrt{6N}\)，\(N=L^4\)，\(f=H_0g\)。为独立求 \(\nabla^2 f\)，在 \(e\) 处把每对共边面都从该正边出发，记为 \(P,Q\)。用
\[
 \sqrt{6N}\, f=\tfrac{12}\beta\sum_p t_p
 -\sum_e\Big|\sum_{p\ni e}d_e t_p\Big|^2,\qquad
 -2d_e t_p\cdot d_e t_q=\operatorname{Re}(PQ)-\operatorname{Re}(PQ^{-1}).
\]
对角部分为 \(4\sum_p(t_p^2-1)\)，非对角化为六步和八步字。两组对每个抽到的输出根均累加完整输入行。M59 是 \(E\sum_{e,k}\mathrm{dist}_2^2|\nabla_k(\chi_e\nabla_e f)|^2/(\beta E|\nabla f|^2)\)，拟合组约 4.33–5.70，对照约 4.87–5.70，未据此验证 (59) 的原档或大格极限。

## 复算文件

* [moments.csv.gz](moments.csv.gz) 无表头，按 \(j\) 外循环、盒号内循环。盒号依次对应 README 的四组。行首为盒号、链号、构形数，再存 \((F,Y,H_0F)\) 的 25 项均值及 25 阶协方差下三角，随后是 \(A\) 与 \(R_-\) 分子矩阵的 10 阶下三角。协方差除以构形数，合并时补链间中心差。见 [moments.cpp](moments.cpp)、[probe.py](probe.py)。
* [ledger.csv](ledger.csv) 只含验证链，前三列后为对照 \(f\) 的均值与二阶矩。其后拟合和对照各十项，依次为五项账、右端、强式、\(E|df|^2\)、距离矩分子（已除 \(\beta\)）、\(E|d(H_0g-f)|^2\)，仍未除以方差。程序另打印配对差与绝对项比。\(\mathrm{IBP}=\operatorname{Cov}(f,H_0f)/E\|\mathcal Df\|^2\)，\(\mathrm{gf}=E\langle\mathcal Df,\mathcal Dg\rangle/s\)。冷、热偏差与一链删除均用同一留出划分。
* [check.py](check.py) 默认仅 Python 3.12、NumPy 1.26。\(\texttt{--selftest}\) 以 C++17/OpenMP 构建 [selftest.cpp](selftest.cpp)，包含规范、平移、两片冻结、原力、Hessian、截断、括号和对照差分。\(\texttt{--full --jobs 8}\) 再从种子重跑到两张表，构建物和原场只在临时目录。GCC 13 和 libstdc++ 本机两表最大绝对差均为零，换正态分布实现可改变随机序列。
* 可选 \(\texttt{--lean}\) 只读项目已有 Lean 4.32 与 Mathlib 缓存。[Audit.lean](Audit.lean) 核四元数实部、极化括号符号、投影亏损、曲率上限、弱耦合系数的代数整理、纯度二阶矩比较和同截面倍时恒等式。没有把分部积分、渐近展开、数值区间或能壳连通性称作形式化证明。
* 可选 [gpu.py](gpu.py) 需 PyTorch，用同一训练矩阵，CPU 白化后在 CUDA 双精度做 720 步归一化梯度迭代。运行 \(\texttt{python3 -IB gpu.py}\)，也可加 \(\texttt{--cpu}\)。四个最小值与 NumPy 广义特征值解最大差 \(2.85\cdot10^{-13}\) 以内，GPU 张量池峰值 2 MiB，不含驱动上下文。没有把采样或分链统计称为 GPU 独立重复。

## 物理反查

1. **紧 U(1) 与三色 Maxwell。** 按 [C36–39](../physical-cross118/README.md) 的紧 Wilson \(B_0\log(1/a),B_0>8\) 输入，先固定物理形状加细。\(v_j=\coth(\pi j/32)\) 的磁亲和上端 \([4v_1v_3/(v_1+v_3)^2]^b\) 在一色、三独立色时约 .7594、.4379，平坦角使热秩发散。三色自由紧 Maxwell 的 \(E=2\pi/x\) 给 \(x=Y\) 时 \(YE=2\pi\)，固定 \(Y\) 伸长 \(x\) 则趋零。固定 \(Z=1,g=1,t=jx/2\)，[guards.py](guards.py) 包含电磁整数通量和两极化的有限截断。\(x=48\to96\) 的 \(K(1)^2/K(2)\) 比，两种形状分别约 8 和 1，方形的通量三迹比约 \(64/27\)。有限热秩不能排除纵向光子。
2. **有物质的共形对照。** SU(2) 两味伴随 Dirac 的两圈系数为 \((2,-40)\)，形式 Banks–Zaks 零点在 \(g^2/(16\pi^2)=1/20\)，不据此确定红外相。[两味伴随的格点研究](https://arxiv.org/abs/0910.4535) 讨论红外定点假设与系统误差。[热边界 \(\mathcal N=4\) 的强耦合研究](https://arxiv.org/abs/0705.0994) 研究非零温屏蔽。两者均没有这里的纯 Wilson 单面条件律。若同比盒尺度极限有真空与正能级，例 \(K(t)=1+3e^{-t/2}\) 同时有有界热秩和严格对数凸。固定温度的屏蔽长度也不能替代零温极限。
3. **双模与假质量。** 令 \(C(t)=(1-L^{-2})e^{-t/\beta}+L^{-2}e^{-t/L^2}\)。\(L=1024,\beta=16\) 时 \(\log[C(t)/C(t+1)]\) 从约 .06250 降到 \(t=32\beta\) 的 \(9.54\cdot10^{-7}\)。小权慢模可被短时 \(\beta^{-1}\) 掩住。沿 \(\beta\asymp\log(1/a)\) 直接把裸格 \(\beta^{-1}\) 除以 \(a\) 更会发散。辅助 \(H_0\) 的谱没有被识别为物理转移根。
4. **固定 \(Z_c\) 的 Ising。** 取临界短边固定则 \(Z_c/u_n\to0\)，离开共同正形状区间。按 [FN §12](../physical-front164/README.md) 的条件链，取 \(\beta=\log2\)，六键七点每个钉场在 \(\{-1,0,1\}\)，2187 种端点矩阵均有行列式 \(4^7 15^6\)。固定横向片距的关联可累积，常数没有给出片距同增的一致控制。若用固定 \(N_\tau=4\) 的热格，也须区别固定格步与固定物理临界长度。
