# 固定谱带的联合全变差，保留低谱实数槽

2026-12-17，JC117–130。强化 [JC106](SHARP.md)，只依赖 [JC1–10](INPUT.md)、[JC16–26](FILTER.md) 和 [JC107](SHARP.md)。这里把低谱也作为独立列出的读数，允许对它用任意有界 Borel 测试。先给定另一端完整场，继而保留两号和完整中段。谱带始终指原单份辅助扩散的 \(H\)。

## 1　固定时长上的条件律

固定分割 \(0<\delta_1<\cdots<\delta_r<32,\ r\ge1\)。取 \(B_0=[0,\delta_1),\ B_j=[\delta_j,\delta_{j+1})\) 对 \(0<j<r\)，\(B_r=[\delta_r,\infty)\)。定义
\[
 \begin{split}
 Y_j &=\mathbf1_{B_j}(H)Y_*,\qquad Y_*=Y/\sqrt V,\qquad
            \mathbf Y=(Y_0,\ldots,Y_r),\\
 d_j(t)&=9\langle\lambda e^{-4t\lambda}\mathbf1_{2\lambda\in B_j}\rangle_{\rm B},
  \quad c_j=d_j(0),\\
 \sigma_j^2(s)&=2\int_0^s d_j(t)\,dt=
       \tfrac92\langle(1-e^{-4s\lambda})\mathbf1_{2\lambda\in B_j}\rangle_{\rm B}.
 \end{split}                                                        \tag{JC117}
\]
这里 \(Y_0\) 是低谱槽，\(U_0\) 才是起点。每个带与 \((0,32)\) 的交含开区间，故 \(c_j,\sigma_j^2(s)>0\) 对固定 \(s>0\) 成立。写 \(\Sigma_s=\operatorname{diag}(\sigma_0(s),\ldots,\sigma_r(s))\)。取独立于原场的标准高斯向量 \(G\)。则对任意固定 \(s>0\)
\[
 \boxed{\quad
 \left\|\mathcal L(U_0,\mathbf Y(U_s))-
        \mathcal L(U_0,(P_s\mathbf Y)(U_0)+\Sigma_s G)\right\|_{\rm TV}
       \longrightarrow0 .
 \quad}                                                             \tag{JC118}
\]
范数按 [JC82](GAUSS.md) 约定。等价地，给定整个 \(U_0\) 的条件律和所列独立分量高斯律的全变差按 \(U_0\) 平均趋零。均值使用各自真实的条件期望。未假定低谱槽方差有上端。

**谱带梯度。** 对任意固定 \(t\ge0\) 有
\[
 E_\rho\left|
    D P_tY_i\cdot D P_tY_j -\mathbf1_{i=j}d_j(t)
          \right|\longrightarrow0,\qquad
 E|D P_tY_j|^2\le C .
 \tag{JC119}
\]
为证它，先取任意固定多项式 \(A,C\)，由 JC16–17、23、26 得
\[
 \frac{D A(H)Y\cdot D C(H)Y}{V}
     \ \longrightarrow\
      9\langle\lambda A(2\lambda)C(2\lambda)\rangle_{\rm B}
                \quad\text{于 }L^1(\rho).
 \tag{JC120}
\]
JC16–17 的多项式计算逐次线性组合即可，无需变换雅可比的符号条件。令 \(F(x)=e^{-tx}\mathbf1_{B_j}(x)\)，则
\(\|D(F(H)-A(H))Y_*\|_2^2=\int |F-A|^2\,d\rho_V^H\)，其中 \(\rho_V^H\) 同 JC107。该积分收敛到 \(9\langle\lambda |F(2\lambda)-A(2\lambda)|^2\rangle_{\rm B}\)。这是 JC107 的弱收敛、所有矩有界及切点无原子，零端乘过 \(x\)，没有对 \(Y_*\) 本身作未加权逼近。先在每个切点的小邻域内线性连接使极限平方误差任意小，再在 \([0,32]\) 一致多项式逼近。原格上先固定该多项式再取极限，区间外的尾由高矩控制。用 Cauchy 处理乘积得 JC119。均方上端直接用谱演算和 \(E|DY_*|^2=O(1)\)。

与 [JC84](GAUSS.md) 相同，对固定参数 \(U\) 及有一致二阶导数上端的测试 \(\Phi\)，令
\(\Phi_t^U(w)=E_G\Phi(U,w+\Sigma_{s-t}G)\)。微分
\(P_t(\Phi_t^U(P_{s-t}\mathbf Y))(U)\)，首末差模按平稳 \(U\) 平均至多
\[
 C_\Phi \sum_{i,j}\int_0^s
    E_\rho\left|D P_tY_i\cdot D P_tY_j-\mathbf1_{i=j}d_j(t)\right|dt=o(1).
 \tag{JC121}
\]
每个交叉项都由 JC119 消去，支配函数用其第二式。下一步去掉对测试导数的要求。

## 2　梯度矩阵局部求逆

有限格上 \(H\) 为紧流形光滑椭圆自伴算子。每个有界谱带投影是有限和，最高带由总量减掉其余，故各 \(Y_j\) 光滑。JC107 和一形式交换给
\[
 \begin{aligned}
 \sum_j\|H Y_j\|_2^2=\|H Y_*\|_2^2&\longrightarrow
                  18\langle\lambda^2\rangle_{\rm B}=1296,\\
 \sum_j\|D^2 Y_j\|_2^2&\le\sum_j(\|HY_j\|_2^2+C\|DY_j\|_2^2)\le C .
 \end{aligned}                                                       \tag{JC122}
\]
确实 \(\|HY_j\|^2=\langle DY_j,H_1 DY_j\rangle\)，零阶势由 \(\mathcal M+2/\beta\ge-CI\) 下控。

令 \(\mathsf C=(D Y_i\cdot DY_j)_{ij},\ \mathsf C_0=\operatorname{diag}(c_j)\)。在 \(\mathsf C_0\) 的一个固定小邻域取一只光滑截断 \(\chi\)，靠中心为一，支撑紧含于正定锥，值在零一间。这里与 JC36 的截断无关。置
\[
 B'_j=\sum_i(\chi(\mathsf C)\mathsf C^{-1})_{ji}D Y_i,\quad
 D_{B'_j}Y_k=\chi(\mathsf C)\mathbf1_{j=k},\quad
 \|B'_j\|_\infty+\|\delta B'_j\|_2\le C,\quad
 E(1-\chi(\mathsf C))=o(1).
 \tag{JC123}
\]
乘子在锥外延零。第一等式后的配对是矩阵乘积。支撑内全部 \(|DY_i|\) 由对角元有界，因此 \(|D\mathsf C|\le C\sum_i|D^2Y_i|\)。分部的散度只含有界乘子乘 \(HY_i\) 和乘子导数配 \(DY_i\)，JC122 即给上端。最后一项用 JC119。这样即使测试在其他实槽有很大的导数，也不会出现这些导数乘只在平均意义上很小的误差项。

还须对另一端的完整场作平滑。固定 \(s>0\)，有
\[
 |DP_s g|^2
  \le \frac{P_s g^2-(P_s g)^2}{2\int_0^s e^{-2Ct}\,dt},
            \qquad \|DP_s g\|_\infty\le C_s\|g\|_\infty .
 \tag{JC124}
\]
由 \(H_1\) 的下界势和 \(H_1D=DH\)，
\(|DP_t h|^2\le e^{2Ct}P_t|Dh|^2\)。可直接对一形式热流模方用最大值原理，协变粗 Laplace 给非正的导数平方项。代入 \(h=P_{s-t}g\)，再从 \(0\) 到 \(s\) 积 \(2 P_t|DP_{s-t}g|^2\) 即得。这里用逐场上确界，常数可依赖固定 \(s\)，无体积因子。

取模至多一的光滑测试 \(\Phi(Z,w)\)，在第 \(j\) 槽对半径 \(\epsilon\) 的光滑概率核 \(\kappa_\epsilon\) 卷积得 \(\Phi^\epsilon\)。令
\[
 F(Z,w)=\int\!\left(\int_0^h\Phi(Z,w-v e_j)\,dv\right)
                         d\kappa_\epsilon(h).
\]
则 \(\partial_jF=\Phi-\Phi^\epsilon\)，\(\|F\|_\infty\le\epsilon\)。由可逆性，以 \(U_s\) 为当前场，给定它后 \(U_0\) 的条件律是从该场出发的 \(P_s\)。对当前场按 JC123 分部得到
\[
 \begin{split}
 &E[(\Phi-\Phi^\epsilon)(U_0,\mathbf Y(U_s))]\\
 &\quad= E_\rho\left[
       (\delta B'_j)\,P_s F(\cdot,w)
           -B'_j\cdot D P_s F(\cdot,w)\right]_{w=\mathbf Y}
                           +O\big(E(1-\chi(\mathsf C))\big)
       =O_s(\epsilon)+o(1).
 \end{split}                                                       \tag{JC125}
\]
最后的 \(D\) 先保持 \(w\) 不动。JC124 对每个参数给相同上端，故之后可代入场依赖的 \(w\)。高斯目标的单槽平滑费用至多 \(C\epsilon/\sigma_j(s)\)。逐槽卷积望远镜，所有中间测试模仍至多一。最终卷积测试有只依赖 \(\epsilon\) 和槽数的二阶导数上端，应用 JC121，再送 \(\epsilon\downarrow0\) 得 JC118。有限格正则测度上的总变差可用紧支撑光滑测试取上确界，以上估计一致，故包含任意 Borel 测试。

## 3　两端、完整中段和低谱实数槽

仍取 [JC106](SHARP.md) 的 \(\mathcal H\)，允许任意 \(t_L\to\infty,\ 2t_L\le m_A\)。上标 \((2)\) 表示在 \(U_0,U_m\) 的两只读数。取互相独立且独立于全部原过程的标准高斯对 \(G_j^{(2)}\)，令
\[
 s_j^2=\tfrac92\langle\mathbf1_{2\lambda\in B_j}\rangle_{\rm B}
       \quad(1\le j\le r).
 \tag{JC126}
\]
则
\[
 \boxed{\quad
 \left\|
  \mathcal L(\mathcal H,Y_0^{(2)},(Y_j^{(2)})_{j=1}^r)
   -\mathcal L(\mathcal H,Y_0^{(2)},(s_j G_j^{(2)})_{j=1}^r)
                    \right\|_{\rm TV}\ \longrightarrow\ 0.
 \quad}                                                             \tag{JC127}
\]
右边仍保留两端**实际低谱**，包括其和中段、真号的全部依赖。可条件于任何 \((\mathcal H,Y_0^{(2)})\) 事件，只要概率有固定正下端，特别包括首末真失配。对 \(r=1\)，这是 JC106 第一行升级到全变差。

先固定 \(s>0\)，令 \(\mathcal H_s\) 同 [JC88](GAUSS.md)。按该式将两号移到 \(s,m-s\)，用两端给定中段后的条件独立及 JC118，再还原真号。所得全变差误差趋零，端点每个槽都改为
\[
             (P_sY_j)(U_s)+\sigma_j(s)G_{0,j},\qquad
             (P_sY_j)(U_{m-s})+\sigma_j(s)G_{m,j}
 \tag{JC128}
\]
及原 \(\mathcal H_s\)。所有高斯相互独立且独立于原过程。保留 \(j=0\) 行。对 \(j\ge1\)，由 JC107 或 JC108 得
\[
 E_\rho|P_sY_j|^2\le e^{-2s\delta_1}E_\rho|Y_j|^2
       \le C e^{-2s\delta_1},\qquad
  0\le s_j^2-\sigma_j^2(s)\le s_j^2 e^{-2s\delta_1}.
 \tag{JC129}
\]
对充分大固定 \(s\)，逐高斯的均值位移和方差变化按密度一阶导数的一范至多付 \(C e^{-s\delta_1}\) 的平均费用。改成独立的 \(s_jG_j^{(2)}\) 后，再单独把 \(j=0\) 行按 JC128 的边缘误差还原为实际 \(Y_0^{(2)}\)，全变差在与独立高斯作积时不增加。充分晚有 \(t_L\ge s\)，可将中段缩回所需区间。先取同史上极限，再送 \(s\to\infty\)，即得 JC127。

若只读端点差，JC115 的中心可以进一步依赖**实际低谱对**。令 \(\Pr'\) 为给定真失配的律，任意 Borel 中心 \(b_L(\mathcal H,Y_0^{(2)})\)，\(a>0\)，则
\[
 \limsup\Pr'\!\left\{
   |Y_*(U_m)-Y_*(U_0)-b_L|\le a\right\}
      \le 2\Phi_{\rm N}\!\left(\frac a{\sqrt{2\sum_{j=1}^r s_j^2}}\right)-1 .
 \tag{JC130}
\]
取中心等于两端低谱差时达到右边。固定切点后才有此结论。若中心不依赖低谱槽，再令 \(\delta_1\downarrow0\) 就给 JC115 的常数 \(3\)。本页未把 \(\chi(\mathsf C)\) 的高概率升级为体积指数，也没有沿 [JC5](INPUT.md) 的整条确定性流线控制任何尖截读数。故不能把 JC127 用作 [JC68](VALUES.md) 中对 \(P\) 随格截谱的许可证。
