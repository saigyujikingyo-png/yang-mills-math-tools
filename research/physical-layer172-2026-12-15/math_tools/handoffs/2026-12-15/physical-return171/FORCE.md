# 总作用量的慢分量与原重配所需的份数

2026-12-17。RT113–130。四维基本 \(SU(2)\) Wilson，无源各向同性，\(V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。以下仅用原律和 [SH34](../physical-shell169/SHELL.md) 的逐面尾。无需指定裸点上的比热上端或压强展开。记 \(D=\beta^{-1/2}\nabla\) 作用在配置空间，\(Y=\beta S,\ f=D Y\) 是一形式，\(M=D f=\operatorname{Hess} S\)，\(H_0=D^*_\rho D,\ H_1=D^*_\rho D+M+2/\beta\) 的前一项在一形式上用粗联络。范数不除体积。由 [WF](../physical-forms162/README.md) 的交织有 \(e^{-tH_1}f=D e^{-tH_0}Y\)。

本页证明
\[
 \boxed{\qquad
 \frac1V\|D e^{-tH_0}Y\|^2
       \le C\left(\frac1{t^2}+\frac{1+\log\beta}{\beta}\right)
                     \qquad(t\ge1).
 \qquad}                                                         \tag{RT113}
\]
因此按 [RT110–112](PATH.md) 的 \(N=n-1\)，原真号在 \(m=m_A\) 处的固定正损失只需
\[
 \boxed{\quad
 N\ge C\left(L^2+\frac{m_A(1+\log\beta)}{\beta}\right)=o(m_A).
 \quad}                                                           \tag{RT114}
\]
这里等式只描述右侧充分门槛相对于 \(m_A\) 的量级，\(N\) 取不小于门槛的奇数即可。用 [DK15](../physical-dirac170/SHELL.md) 的 \(m_A\gtrsim X L^2\log X\)。可同时与 [RT36、39](TIME.md) 取较小的充分门槛。RT114 针对固定原色、同名边、全程均匀重配，没有对每一步重新生成独立伙伴。亦未把 \(n>2\) 的结果套给固定两份。

## 1　不能漏掉的点规方向

在正边起点的右不变架中，记
\[
 (T_\nu v)(x)=\operatorname{Ad}(U_{x,\nu})\,v(x+\hat\nu),\quad
 B_\nu=I-T_\nu,\quad Gv=(B_\nu v)_\nu,\quad
 \Delta=\sum_\nu B_\nu^*B_\nu .
\]
\(G\) 把点李代数送到点规轨道的边速度，未缩放。 \(\Delta\) 对每根轴向分量各自作用，不在配置空间上微分。逐场
\[
        M=\Delta-GG^*+E,\qquad
 E_{ij}=0\quad\text{在固定邻域外},\quad
 |E_{ij}|\le C\sum_{p\ {\rm 邻}\ i}|1-U_p|.                        \tag{RT115}
\]
可直接逐面核对。扁平恒等场处面 Hessian 二次型为
\(\sum_{\nu<\mu}|B_\nu v_\mu-B_\mu v_\nu|^2\)，因为
\(S_p=|1-U_p|^2/2\)。普通平移对易，恰是 \(\Delta-GG^*\)。任一指定矩阵块只读固定边长的开盒，三项在点规下作同一共轭。把此盒按固定轴次序树规，每边至一的弦距至多邻域内有限张面弦距之和，证明同 [RT52 后](CUT.md)。三项的块均光滑、导数有绝对上端，故得 RT115。不要求全格存在单一平坦标架。

令 \(u\) 是点规不变标量的光滑梯度，或这样的标量梯度谱滤波所得一形式。点规不变性和等变性分别给
\[
             G^*u=0,\qquad
             |(D u)G|_{\rm HS}^2\le C\beta^{-1}|u|^2 .          \tag{RT116}
\]
这里 \(D u\) 的**列**是沿各边方向的导数。给点正交基向量 \(e_a\)，生成场 \(Z_a=Ge_a\)，因点规等距且 \(u\) 等变，\([Z_a,u]=0\)。无挠联络给 \(\nabla_{Z_a}u=\nabla_u Z_a\)。每个 \(Z_a\) 只动一个星，一阶导数在该星有绝对上端，平方求和得第二式。第一式不能代替第二式。

## 2　四维协变 Green 矩阵

置
\[
 \lambda=\beta^{-1/2},\quad R=(\Delta+\lambda)^{-1},\quad
                   J=1+\log\beta .
\]
\(R\) 是逐配置的有限矩阵，绝不与 \(H_1\) 交换。若 \(i,j\) 为带颜色和轴向的边坐标，有逐场估计
\[
 \|R\|_{\rm op}\le\lambda^{-1},\quad
 |R_{ij}|\le C,\quad |(R^2)_{ij}|\le CJ,\quad
 \sum_j |R_{ij}|\le C/\lambda,\quad
 {\rm Tr}\,R\le CV,\quad {\rm Tr}\,R^2\le CVJ .                    \tag{RT117}
\]
确实 \(R\) 的几何级数以 \(8+\lambda\) 除八个邻项，每条路径的伴随搬运正交，绝对值按无连接标量 Green 核支配，平方也如此。标量对角为 \(V^{-1}\sum_\theta(\omega_\theta+\lambda)^{-1}\)，平方核对角把幂换为二。非零频按四维半径分带，分别至多 \(C,\ C J\)。零频两项至多 \(1/(V\lambda)\) 和 \(1/(V\lambda^2)\)，按格史可忽略。非对角用正性，行和用标量常向量。

以 \(K_i=D_i\Delta\) 表示作为边自同态的协变导数，包含同边右架联络交换子。 \(K_i\) 只在距 \(i\) 固定半径的行和列上非零，范数 \(\le C/\sqrt\beta\)。写 \(N_i\) 为这个有限邻域，逐列有
\[
 D_i R=-R K_i R,\qquad
 |R K_i v|\le C\sqrt{J/\beta}\ |v|_{N_i},\qquad
 |(R^a K_i v)_i|\le
       C\beta^{-1/2}J^{a-1}|v|_{N_i}\quad(a=1,2).                 \tag{RT118}
\]
第二项按有限列合并，用 \((R^2)_{jj}\)；末项只用指定的局部矩阵元。联络项也是 \(\beta^{-1/2}\) 乘固定常数的反对称块，支撑的判别与普通微分相同。这里 \(D_i\) 沿配置边微分，不是格点差。

## 3　原力的逆像只有体积级平方范数

首先
\[
                         \|Rf\|^2\le C V.                         \tag{RT119}
\]
这是原测度下的平方积分。逐场算子范数给出的 \(O(\beta V)\) 太大。令 \(r=\|Rf\|\)。以 \(R^2 f\) 作全场的球散度分部，\(\operatorname{div}_\rho=\operatorname{tr}D-\langle f,\cdot\rangle\) 给
\[
 r^2=E_\rho{\rm Tr}(R^2 M)
       -E_\rho\sum_i[(R K_i R^2 f)_i+(R^2K_i R f)_i].              \tag{RT120}
\]
RT115 中的点规项给非正 \(-|RG|_{\rm HS}^2\)。正主项
\({\rm Tr}(R^2\Delta)\le{\rm Tr}R\le CV\)。曲率项用 RT117 和逐面 \(E|1-U_p|\le C/\sqrt\beta\)，至多 \(CVJ/\sqrt\beta\)。按 RT118 及固定重叠，最后两项绝对值之和至多
\[
 C\sqrt{V/\beta}\,(\|R^2 f\|+Jr)
       \le C\sqrt{V/\beta}\,(\lambda^{-1}+J)r\le C\sqrt V\,r .
\]
这给 RT119。特别在第一项只取指定矩阵元，不能用整个列的二范替代而不重算 \(\lambda\)。

下面收集同一档的误差：
\[
 \|E R f\|^2+ E_\rho|R E|_{\rm HS}^2+
       \sum_i\|(D_i R) f\|^2
           \le C VJ/\beta .                                      \tag{RT121}
\]
第二项按 \(E\) 的每列局部支撑、RT117 的列平方和和 SH34。第三项按 RT118、119 直接求和。第一项需核对关联。逐面 \(\Pr(\sqrt\beta|1-U_p|\ge z)\le C e^{-c z^2}\)，由 SH34 以及 \(\beta |1-U_p|^2/2=\beta S_p\)。因此在单行 \(i\) 的固定邻域，除 \(O(\beta^{-8})\) 例外外，行元 \(E_{ij}\) 至多 \(C\sqrt{J/\beta}\)。合格项直接用 RT119。例外按逐行 Cauchy，用 \(E_{ij}\) 一致有界和 \(\|(R f)_j\|_{L^4(\rho)}\le C/\lambda\)。后式由 RT117 证明中的确定标量核支配和 \(\|f_i\|_{L^4}\le C\) 得到，逐面力的范数至多 \(C\sqrt\beta|1-U_p|\)。于是每行例外至多 \(C\beta^{-4}/\lambda^2\)，不对全格取并。

## 4　把标量低频与总作用量配对

设 \(u\) 如 RT116，且
\(\|u\|\le1,\ \|H_1 u\|\le1/t,\ t\ge1\)。由 \(M\) 有确定的算子下端 \(-C\) 及一形式二次型，\(\|D u\|\le C\)。对 \(R f\) 作一次分部得精确的式子
\[
 \langle H_1u,R f\rangle
  =\langle Du, R M\rangle
    +\sum_i\langle D_i u,(D_i R)f\rangle
    +\langle u,(M+2/\beta)R f\rangle .                            \tag{RT122}
\]
内积包含原场积分，矩阵用 Hilbert–Schmidt 内积。第二项绝对值 \(\le C\sqrt{VJ/\beta}\)。最后一项由 RT115、116、119、121 得
\[
            \langle u,(M+2/\beta)R f\rangle
                  =\langle u,f\rangle+O(\sqrt{VJ/\beta}).        \tag{RT123}
\]
因 \(MR=I-\lambda R-GG^*R+ER\)，规向项在左边被杀掉。第一项的点规项在**另一侧**，必须单独处理：
\[
 \begin{split}
 \langle Du,RM\rangle
 &=\langle Du,I\rangle-\lambda\langle Du,R\rangle
          -\langle(Du)G,RG\rangle+\langle Du,RE\rangle\\
 &=\langle u,f\rangle+O(\sqrt{VJ/\beta}).
 \end{split}                                                       \tag{RT124}
\]
给定右架，\(\langle Du,I\rangle=E\operatorname{tr}Du=\langle u,f\rangle\) 再用一次原律分部。其余三项按 RT117、116、121；特别 \(G\) 的算子上端固定，故 \(\|RG\|_{\rm HS,L^2}\le C\sqrt{VJ}\)。两处主项**同号**。合并即
\[
            2|\langle u,f\rangle|
               \le C\sqrt V\big(t^{-1}+\sqrt{J/\beta}\big).
 \tag{RT125}
\]
可取 \(u=e^{-tH_1}v\)，其中 \(v=e^{-tH_1}f/\|e^{-tH_1}f\|\)，零情形平凡。由交织，\(u\) 是点规不变标量的梯度，谱定理给两个范数条件，且 \(\langle u,f\rangle=\|e^{-tH_1}f\|\)。这证明 RT113。整个计算在有限格上进行，所有分部先对光滑列，\(R\) 的分母严格正。特别 \(R\) 只是一份证明确界的试量，不是对 \(H_1\) 低谱的求逆。

## 5　只把慢分量放进原路径上端

取 \(t=\sqrt\beta,\ F=e^{-tH_0}Y,\ Z=(Y-F)/\sqrt V\)，记 \(d_\beta=J/\beta\)。由 RT113、SH34 和谱定理
\[
 E |D F|^2\le C V d_\beta,\qquad
 E Z^2\le t V^{-1}\|D Y\|^2\le Ct .                              \tag{RT126}
\]
末式只用 \((1-e^{-x})^2\le x\)，无须 \(\operatorname{Var}(Y)/V\) 有界。在任意集合 \(E_0\) 上有
\[
 E\,1_{E_0}|D Z|^2
      \le C[\Pr(E_0)+d_\beta+e^{-cV}].                            \tag{RT127}
\]
确实 \(|D Y|^2\le C Y\) 逐场成立，在 \(Y\le AV\) 上除 \(V\) 有常数上端。补集用 SH34 的 \(E e^{Y/2}\le C^{6V}\)，\(A\) 固定充分大。

在 [RT112](PATH.md) 取 \(m=m_A,\ r=\sqrt N\)，RT126–127 和 Chebyshev 给
\[
 p(m)-\eta_{m,N}(4)
 \le C\left[ \frac{m d_\beta}N+\frac{t}N
                +\frac{mt}{N^2}+\frac{m}{N}e^{-cV}\right].        \tag{RT128}
\]
因 \(m_A\gg L^2,\ \beta=O(\log L)\)，有 \(t/(m_A d_\beta^2)=o(1)\)，故
\[
 N\ge C_1 m_A d_\beta
 \ \Longrightarrow\
                 \eta_{m_A,N}(4)\ge1/8                            \tag{RT129}
\]
对充分大固定 \(C_1\) 成立。按 RT106，分层表 \(\mathcal B_{m_A}\) 有固定正下端。再由 RT109 得
\[
 N\ge C_1m_A d_\beta
 \quad\Longrightarrow\quad
 1-\Gamma_{m_A}^{(n)}
  \ \ge\ c\,\mathcal D_{m_A}(Jh)
  \ \ge\ \frac{c'}{1+\mathcal G_{\rm lay}/N}-o(1).
 \tag{RT130}
\]
此处 \(m_A\le e^{o(V)}\) 可由 [RT58](SWAP.md) 的任一档给出。用 \(\mathcal G_{\rm lay}\le CL^2\) 即为 RT114。该结论允许 \(m_A\) 很大，仍是充分门槛；若它超过 \(V\)，应与 RT36、RT39 的时间无关门槛择小使用。辅助分量 \(d_\beta\) 没有物理传递质量的含义。
