# 粗 Wilson 环的主对数势和逐尺度平方损失

在周期格的给定链接构型上，记 \(W_B(x;\mu,\nu)\) 为从 \(x\) 出发、边长为 \(B\) 的正向方环。取酉表示 \(\rho\)，矩阵维数为 \(D\)，基本面缺额为 \(p(H)=1-\operatorname{ReTr}\rho(H)/D\)。以下所有作用均未乘裸系数 \(\beta\)。每个 \(b\times b\) 粗环在周期覆盖格上可以剥为 \(m=b^2\) 个运至共同基点的细面 \(Q_1\cdots Q_m=H\)，其缺额为 \(p_j=p(Q_j)\)。[剥面与精确矩阵平方恒等式](wilson_block_action.md) · [固定提交的 Wilson 势](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33)

## 两端的平方缺额

写 \(v_j=\rho(Q_1\cdots Q_j)/\sqrt D\)，\(v_0=I/\sqrt D,\ a_j=v_j-v_{j-1}\)。在矩阵的实 Hilbert–Schmidt 内积下，\(\|v_j\|=1,\ \|a_j\|^2=2p_j\)。单块余项为
\[
 {\cal R}=m\sum_{j=1}^m p_j-p(H)
       =\tfrac m2\sum_j\|a_j-\bar a\|^2,\qquad
 \langle v_j,a_{j+1}-a_j\rangle=-p_{j+1}-p_j .
\]
相邻差平方和至多为 \(4\sum_j\|a_j-\bar a\|^2\)。Cauchy–Schwarz 遂给 \(m\ge2\) 时
\[
 {\cal R}\ge\tfrac m8\sum_{j<m}(p_j+p_{j+1})^2
          \ge\tfrac m8\sum_{j=1}^m p_j^2 .                        \tag{1}
\]
因此任意在该表示中有正面缺额的块都严格损失作用。取作用密度趋零的构型，损失占作用的比例仍可趋零。

粗端点给出另一种下界。令 \(e^{i\theta_\alpha}\) 为 \(\rho(H)\) 的本征值，\(-\pi\le\theta_\alpha\le\pi\)，定义
\[
 \Phi_m(H)=\frac{m^2}{D}\sum_{\alpha=1}^D(1-\cos(\theta_\alpha/m)).
\]
在 \(-1\) 本征空间任选角的符号，不影响定义。则
\[
       m\sum_jp_j\ \ge\ \Phi_m(H)\ \ge\ p(H),                   \tag{2}
\]
且在全酉群中，固定端点、步数后，左端的精确最小值为 \(\Phi_m(H)\)。证明时取 \(\rho(H)\) 的正交本征基 \(v_\alpha\)，逐个跟踪酉乘积作用在 \(v_\alpha\) 上的单位向量链，把复单位球视为实球面。首尾球面距离为 \(|\theta_\alpha|\)，各步距离 \(s_j\in[0,\pi]\) 之和至少同它一样大。先把步角缩小到和等于 \(|\theta_\alpha|\)。在总和不大于 \(\pi\) 时，将任意两个角取平均会使 \(\sum_j(1-\cos s_j)\) 下降或不变，这由余弦和积公式直接得到。等步的值为 \(m(1-\cos(\theta_\alpha/m))\)。在各本征列求和即得下界；取同一个酉主根的连续幂达到等号。限制到 \(\rho(G)\) 时，下界仍然成立，达到最小值所需的根可能在该像之外。

更精确地，令 \(q_\alpha=1-\cos\theta_\alpha\)。函数 \(y(q)=m^2[1-\cos(m^{-1}\arccos(1-q))]\) 的 Taylor 展开有 \(a_0=0,\ a_1=1\)，并满足 \((j+1)(2j+1)a_{j+1}=(j^2-m^{-2})a_j\)。这是代入 \(q(2-q)y''+(1-q)y'+m^{-2}y=1\) 的系数递推。在 \(0\le q<2\) 该级数收敛，余项非负；\(q=2\) 用连续性。因此
\[
 \Phi_m(H)-p(H)\ge\frac{1-m^{-2}}{6D}\sum_\alpha q_\alpha^2
                      \ge\frac{1-m^{-2}}6 p(H)^2 .                \tag{3}
\]
原余项精确等于 \(m\sum p_j-\Phi_m(H)\) 与 \(\Phi_m(H)-p(H)\) 的和。前者计量给定端点时超过等步酉路径最小值的代价，后者来自迹缺额和主角平方的非线性。

## 逐尺度求和及主对数作用

定义 \(P_B=\sum_{x,\mu<\nu}p(W_B)\)，\(Q_B=\sum_{x,\mu<\nu}p(W_B)^2\)，\(E_B=P_B/B^4\)。这里每个细格点都是起点。将 \(bB\) 方环分成 \(b^2\) 个 \(B\) 方环，平移求和后每个 \(B\) 方环出现 \(b^2\) 次。因而对任意 \(b\ge2\)
\[
 E_B-E_{bB}\ge\frac{Q_B}{8B^4},\qquad
 E_B-E_{bB}\ge\frac{1-b^{-4}}6\,\frac{Q_{bB}}{(bB)^4}.       \tag{4}
\]
两个下界分别成立，不作相加。对任一整倍尺度链 \(B_0=1,\ B_{j+1}=b_j B_j\)，
\[
 \sum_{j<k}\frac{Q_{B_j}}{B_j^4}
        \le8\left(S_{\rm fine}-\frac{P_{B_k}}{B_k^4}\right).
\]
这些全起点式可分别用于每一平面方向，周期卷绕按重数计算。只有把 \(E_B\) 解释成 \(B^{d-4}\) 乘平移粗格的平均作用时，才需要 \(B\) 整除各周期。

分根势还可以逐层复合。把每个 \(Q_j\) 在酉群中分成 \(n\) 份等主角步，再对 \(mn\) 步使用 (2)，得到 \(m\sum_j\Phi_n(Q_j)\ge\Phi_{mn}(H)\)。所以
\[
 E^\Phi_B=B^{-4}\sum_{x,\mu<\nu}\Phi_{B^2}(W_B),\qquad
        E_{bB}^{\Phi}\le E_B^{\Phi}\le S_{\rm fine}
\]
对从细格开始的整倍尺度成立，且 \(E^\Phi_B\ge E_B\)。定义 \(\mathcal L(H)=(2D)^{-1}\sum_\alpha\theta_\alpha^2\)，即酉表示中最短对数的归一化半平方范数。由 \(\sin v/v\) 在 \(0\le v\le\pi/2\) 递减，得
\[
 \frac1{B^4}\sum_{x,\mu<\nu}{\cal L}(W_B)
 \le \left[\frac{\pi}{2B^2\sin(\pi/(2B^2))}\right]^2 S_{\rm fine}.
                                                                    \tag{5}
\]
前因子为 \(1+O(B^{-4})\)。对任意构型，细 Wilson 作用因此都控制粗端点的全酉主对数平方作用。

## 临界维数的尖锐构型

取 \(SU(2)\) 基本表示及边长 \(L\) 的周期格，\(\delta=2\pi/L^2\)，在 \(xy\) 平面的一份 \(U(1)\) 子群中置
\[
 U_x(x,y)=e^{-i\delta y\sigma_3},\qquad
 U_y(x,y)=
 \begin{cases}
 e^{i\delta Lx\sigma_3},&y=L-1,\\
 I,&y<L-1.
 \end{cases}
\]
其余方向的链接为 \(I\)。利用 \(e^{i\delta L^2\sigma_3}=I\)，包括周期接缝的每张 \(xy\) 细面都等于 \(e^{i\delta\sigma_3}\)，其他面缺额为零。固定 \(b\) 并取 \(L\) 为 \(b\) 的倍数，每张 \(b\times b\) 方环有角 \(m\delta,\ m=b^2\)。对充分大的 \(L\)，
\[
 1-\frac{E_b}{S_{\rm fine}}
 =1-\frac{1-\cos(m\delta)}{m^2(1-\cos\delta)}
 =\frac{m^2-1}{12}\delta^2+O_m(\delta^4).
\]
在四维，\(S_{\rm fine}=L^4(1-\cos\delta)\to2\pi^2\)。因此即使总作用有非零极限，相对收缩率依然能趋零。又因 \(p_f\sim\delta^2/2\)，(1)、(4) 的输入端 \(\sum p_f^2\) 的次数不能在体积一致的正系数前降至 \(2-\alpha,\ \alpha>0\)。在未越过主支时，精化能量 \(E_b^\Phi=S_{\rm fine}\) 精确成立，普通 Wilson 的损失已全部由 (3) 所考察的端点非线性产生。

## 带源配分函数与时间核

设 \(b\) 整除各周期，\(\Phi_\sigma\) 表示原点偏移 \(\sigma\) 的直边阻塞映射，\(\widetilde S_c=\sum_{p_c}\Phi_{b^2}(U_{p_c})\)。不同粗边使用不相交的细链接集合，因此对每个固定 \(\sigma\)，细乘积 Haar 在此映射下推前恰为粗乘积 Haar。对任意有界实的粗构型函数 \(F\)，平移平均 (2)，再用 \(b^d\) 重 Hölder 不等式，得到
\[
 \int \exp\!\left[-\beta S_f+b^{-d}\sum_\sigma F(\Phi_\sigma U)\right] dH_f(U)
    \le\int \exp[-\beta b^{d-4}\widetilde S_c(V)+F(V)]\,dH_c(V). \tag{6}
\]
取 \(F=0\) 给出未归一化的配分函数比较，四维的粗端系数仍为 \(\beta\)。若 \(\nu\) 是平移不变细 Gibbs 律在单个偏移处的真实边际，\(\tilde\mu_c\) 为式 (6) 右侧零源归一化 Gibbs 律，则
\[
 D_{\rm KL}(\nu\Vert\tilde\mu_c)\le \log(\widetilde Z_c/Z_f).
\]
这是相对熵的数据处理不等式，结合 \(\beta b^{d-4}\mathbb E_\nu\widetilde S_c\le\beta\mathbb E_{\mu_f}S_f\) 的结果。源在左端按偏移平均，零源配分函数一般也不同。由 (6) 求导不能直接得到单个偏移处的连通关联或转移谱隙。

即使 (6) 的配分函数比较成立，粗时间核也可能失去反射正性。对 \(SU(2)\)，\(m>1,\ t>0\)，取 \(k(\theta)=\exp[-t m^2(1-\cos(\theta/m))]\)，其中 \(0\le\theta\le\pi\)。令 \(f(\theta)=\sin\theta\,k(\theta)\)。自旋 \(l/2\) 的中心核角色系数与 \(\int_0^\pi f(\theta)\sin((l+1)\theta)d\theta\) 同号。函数满足 \(f(0)=f(\pi)=0,\ f''(0)=0,\ f''(\pi)=-2k'(\pi)>0\)。三次分部积分和 Riemann–Lebesgue 引理给出
\[
 \int_0^\pi f(\theta)\sin((l+1)\theta)d\theta
   =\frac{(-1)^{l+1}[-2k'(\pi)]+o(1)}{(l+1)^3}.
\]
于是所有充分大的偶数 \(l\) 都给出负系数，包含中心偶表示。在具有三条空间自环的单点周期格，\(F_l=\sum_i\chi_l(U_i)\) 是规范不变、逐方向中心偶的立方标量，三条相同时间卷积的乘积在它上面的本征值也为负。对任意严格正、具有这些对称性的连续磁因子 \(M\)，取 \(M^{-1}F_l\) 即在 \(MDM\) 上产生负二次型。要在时间方向保持通常的正 Wilson 转移，可在配分函数上界中将时间面的 \(\Phi_m\) 放宽回 \(p\)，并保留空间面的加强。[Wilson 正转移的原始构造](https://doi.org/10.1007/BF01614090)

复核脚本检验 \(U(2),U(3),U(6)\) 中的矩阵路径、两端平方界及分根复合，逐面检查周期磁通接缝，并独立积分高自旋系数。取 \(m=4,\ t=1\) 时，\(l=500\) 的正弦积分乘 \((l+1)^3\) 得 \(-0.05215882\)，渐近值为 \(-0.05216082\)。[独立数值复核](wilson_block_refinement.py)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -m scalar.wilson_block_refinement
