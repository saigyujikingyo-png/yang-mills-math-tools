# 原 Wilson 扭转迹与定时作用的双侧 \(h^{2/3}\) 误差

用 [ACTION (A1)](../spatial-action81/ACTION.md) 的时长、归一及端点约定。固定紧连通群，李代数非阿贝尔简单，固定忠实酉表示，允许中心商。记
\(h=\beta^{-1/2}\)，三条周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod_iL_i\)，
\(\tau=nh\in[P_0^{-1},P_0]\)，\(P_0\) 为 \(L,1+|\log h|\) 的任一固定正多项式。\(P_*,O_*\) 允许依赖 \(P_0\) 并乘这两个量的固定多项式。
令 \(T=P B_\beta P/\lambda_0\)，\(P\) 是全部站点规变的 Haar 投影，\(\lambda_0\) 为实际首值。对每个 \(\zeta\in Z(G)^3\)，
\[
 \boxed{\begin{split}
    Y_n(\zeta)&=\operatorname{Tr}(U_\zeta T^n),\\
    \mathcal I_\zeta(\tau)
      &=\inf_{x\in H^1([0,\tau];Q),\ x(\tau)=\zeta x(0)}
          \int_0^\tau
              \left\{\tfrac12|\dot x(t)|_Q^2+
                    \operatorname{Tr}\omega(\Delta_{x(t)})-F_0\right\}dt,\\
    \left|-h\log Y_n(\zeta)-\mathcal I_\zeta(nh)\right|
      &\le O_*(h^{2/3}).
 \end{split}}                                                       \tag{U17}
\]
\(Q\) 是真平坦表的规商，在每个分支用原表诱导的内在长度度量，已计体积。势只在平坦表上读协变频率。正迹不除以标号数。正迹的下端为 [MARKOV (W4)](../small-bridge81/MARKOV.md)。这里证明其上端，即负对数的下端。

## 1　先在原概率下截断

用 [LOWER (W2)](../small-bridge81/LOWER.md)，
\[
 Y_n(\zeta)=\int_{G^V}dg\int\prod_{j=0}^{n-1}dX_j
       \prod_{j=0}^{n-1}\frac{B_\beta(X_{j+1},X_j)}{\lambda_0},
       \qquad X_n=\mathcal O X_0,\qquad \mathcal O X=g\cdot(\zeta X).
\]
所有底测度为概率 Haar。由 [LOCAL (A18)](../spatial-action81/LOCAL.md)，取一份固定 \(P_1\)，把此式限制在
\(W(X_{j+1},X_j)\le P_1\) 的全部 \(n\) 个条件上，所得 \(Y_n^{\rm cut}\) 满足
\[
     0\le1-Y_n^{\rm cut}/Y_n=O_N(h^N)
                       \qquad\text{对任一固定 }N .                   \tag{U18}
\]
这里的 \(W\) 在 [GAUSS](GAUSS.md) 定义。所需结论先对**已经给定标号**的真概率成立，再取正迹。不能用未除以扭转分母的绝对小尾替代。随后对每个 \(g\) 一致估截断积分。

## 2　粗时间网的平移与实际倾斜

按 [SHIFT](SHIFT.md) 将表列作 \(\mathcal O\) 延长并取阶梯函数 \(X(t)\)，令 \(B=\lceil\tau h^{-1/3}\rceil,\ d=\tau/B\)。对每个 \(\xi\in[0,d)\) 取
\[
   k_i=\left\lfloor(\xi+i d)/h\right\rfloor,\qquad
   l_i=h(k_{i+1}-k_i),\quad 0\le i<B,\qquad k_B=k_0+n .
\]
每个 \(l_i=d+O(h)>0\)。对 \(\xi\) 均匀平均
\(\sum_i |X_{k_{i+1}}-X_{k_i}|^2/(2d)\)，得到 \(\mathcal K_d(X)\)。故对每条保留路径，可选一份整数网使此和不小于 \(\mathcal K_d(X)\)。

截断条件保证每个速度
\(v_i^*=(X_{k_{i+1}}-X_{k_i})/l_i\)
都在半径 \(P_2\) 的固定实环境球中。在此球取一份 \(d\)-网并选 \(|v_i-v_i^*|\le d\)。令 \(v(j)=v_i\) 于 \(k_i\le j<k_{i+1}\)，则
\[
 \begin{split}
 h\sum_{j=k_0}^{k_0+n-1}
     \left(\frac{\langle v(j),X_{j+1}-X_j\rangle}{h}
                        -\frac{|v(j)|^2}2\right)
    &=\sum_{i<B}\left\{
      \frac{|X_{k_{i+1}}-X_{k_i}|^2}{2l_i}
                   -\frac{l_i}2|v_i^*-v_i|^2\right\}\\
    &\ge\mathcal K_d(X)-O_*(h^{2/3}).
 \end{split}                                                        \tag{U19}
\]
把分母 \(l_i\) 换成 \(d\) 的相对误差为 \(O(h/d)\)，对应的动能和至多 \(P_*\)。两端 \(U\) 的平均逐步乘 \(h\) 相加精确等于 \(\int_0^\tau U(X(t))dt\)，因为 \(\mathcal O\) 保持 \(U\)。由 (U13)，(U19) 加上这一项至少为 \(\mathcal I_\zeta(\tau)-O_*(h^{2/3})\)。

## 3　只对有限份确定的转移乘积取上端

对每条保留路径，上述选择把乘积
\(\prod B_\beta/\lambda_0\)
控制在
\[
 \exp\!\left(-\frac{\mathcal I_\zeta(\tau)-O_*(h^{2/3})}{h}\right)
        \prod_{j=k_0}^{k_0+n-1}K_{v(j)}(X_{j+1},X_j)
\]
以下。这里 \(K_v\) 是 (U1) 中的核。直接对**所有**可取网和方向求正和即可。时间网至多 \((2n+1)^{B+1}\) 份，方向序列至多
\((1+C P_2/d)^{C V B}\) 份，故计数的对数乘 \(h\) 为 \(O_*(h^{2/3})\)。

每一份确定的选择可将初片移到 \(k_0\)，越过时缝的部分整体以 \(\mathcal O\) 换元，Haar 体积不变。终片与新初片仍相差 \(\mathcal O\)。因此积分是 \(n\) 份算子乘积和一个酉变换的迹。取两份 Hilbert–Schmidt 范数、其余取算子范数，按 (U1) 得上端 \(\exp(O_*(1)+n O_*(h^{2/3}))\)。先前的计数已覆盖选择对场的依赖。恢复 \(dg\) 积分与 (U18)，即得 (U17)。

## 4　逐个被保持分支

取空间表中各平坦分支 \(\mathcal F_A\) 的互不相交开管，半径取同一个充分小的 \((C(1+L)^C)^{-1}\)，小于 [FIELD (1458)](../small-shape80/FIELD.md) 间隔的四分之一。以 \(Y_{n,A}\) 表 §1 的原正积分在所有空间片都在这份管内的部分。若 \(\zeta\) 保持该分支，则
\[
            |-h\log Y_{n,A}(\zeta)-\mathcal I_{A,\zeta}(\tau)|
                         \le O_*(h^{2/3}).                           \tag{U20}
\]
其余路径总积分至多 \(e^{-h^{-4/3}/2}\)。这里其余路径指扣除**全部被保持分支的整圈管内事件之并**的余集。

先证余集上端。若每一步 \(W\le h^{-4/3}\)，则由 (1462) 各片距真平坦表至多 \(P_*h^{1/6}\)，相邻表在时间规下相距至多 \(P_* h^{1/3}\)。故最近分支沿整圈相同，包括根据 \(\mathcal O\) 延长的端片。这要求分支被保持。余集至少有一步超过该门槛，直接对原正积分用总归一常数至多 \(\exp(P_*/h)\) 得所称上端。

分支正质量的下端直接用 [SCALE (W18)](../small-bridge81/SCALE.md) 的极小路小管。要证上端，(U13)–(U19) 的确定估计对一份被保持分支原样适用，需要单独核实 (U18) 在给定分支后也成立。可在未取时间规的原变量上施加整圈管条件，因为每一份空间管规不变，且被 \(\zeta\) 保持。下面逐项说明 [LOCAL](../spatial-action81/LOCAL.md) 中条件概率需要的变化。

* (W18) 和 [SHORT (1522)](../small-shape81/SHORT.md) 给 \(Y_{n,A}\ge e^{-P_*/h}\)。还原逐电归一与实际首值后，原 Haar 积分仍不小于 \(e^{-P_*'/h}\)。直接用原指数尾便得总价至多 \(nP_*\) 的超多项式高概率，因为 \(nh\) 有逆多项式下端。此处 \(n\le h^{-5/4}\)，从 \(b_0=\lfloor n/16\rfloor\) 起步即可，长度至少 \(b_0\) 的窗均价用总价控制。无需在受限管内调用整圆真空。
* (A20) 成立时，两端最近平坦表都在该分支，距离实端片至多 \(P_*\sqrt h\)。长窗分母的短测地段、中间真平坦路及所取扰动球全在该管内。条件分子的底体积只会更小，故 (A21) 的证明不变。
* 对 (A23) 的固定窗，若指定外端点及内部时间边后所需事件非空，首端在距 \(\mathcal F_A\) 至多 \(P_*\sqrt h\) 处。仿射 Gaussian 半质量集的每一片在时间规下距首端至多 \(C h b\sqrt M\le P_*\sqrt h\)，此处 \(b\le h^{-1/2}\)，\(M\) 为当前均价上端。因此分母所用的半质量集也在管内，(A23) 与其后的递推均可使用。

这给出相对于 \(Y_{n,A}\) 自身的截断误差。再用 (U13) 的分支式完成 (U20)。

## 5　固定空间的路径集中，含任意有限组时间片

固定三个空间周期，令 \(\tau_h=nh\to T_0\in(0,\infty)\)。采用 §1 的时间规，保留末规变 \(g\)。把 \(X_j\) 放在 \(j/n\)，在实矩阵环境 \(\mathbb E\) 作逐段线性插值，记成 \(\gamma_h\)。以 \(\nu_h\) 表示原正积分在
\(\mathscr P=C([0,1],\mathbb E)\times G^V\) 上的推送，第一因子取一致距离，\(\nu_h(\mathscr P)=Y_n(\zeta)\)。定义
\[
 \mathscr A(\gamma,g)=
 \frac1{2T_0}\int_0^1|\gamma'|^2 ds+
                 T_0\int_0^1D(\gamma(s))\,ds
\]
于 \(\gamma\in H^1([0,1],\mathcal F)\)，\(\gamma(1)=g\cdot(\zeta\gamma(0))\)，其余为 \(+\infty\)。那么对每个闭集 \(C\) 和开集 \(O\)，
\[
 \boxed{\quad
  \limsup_{h\downarrow0} h\log\nu_h(C)\le-\inf_C\mathscr A,\qquad
  \liminf_{h\downarrow0} h\log\nu_h(O)\ge-\inf_O\mathscr A .
 \quad}                                                             \tag{U21}
\]
按 (1482)–(1485)，作用下确界为 \(\mathcal I_\zeta(T_0)\)。给定扭转的真概率因而有好速率函数 \(\mathscr A-\mathcal I_\zeta(T_0)\)。此处不将 (U18) 的任意幂小误差直接看作指数小。

**上端。** 任给 \(M>0\)，先删去 \(h\sum W_j>M\)。同 [ACTION (A4)](../spatial-action81/ACTION.md)，把整圆价减半，每一行积分至多固定常数，闭合的一步至多 \(e^{C(1+|\log h|)}\)。于是所删积分的 \(h\) 倍对数上极限至多
\(C T_0-M/2\)。所余路径均有
\[
 \int_0^1|\gamma_h'|^2ds=n\sum_j|X_{j+1}-X_j|^2\le2M\tau_h,\qquad
    \max_j\eta(X_j)\le C_M h^{1/4}.
\]
第二式用 \(S(X_j)\le C hM\) 和 (1462)。这些路径及 \(g\) 在一个固定紧集内，每个一致极限都是实际平坦 \(H^1\) 路，并保留末规变。

先固定任意一份有限时间分割 \(0=s_0<\cdots<s_J=1\)，在格上取 \(k_i=\lfloor n s_i\rfloor\)。对任意固定实环境向量 \(v_i\)，[GAUSS §3](GAUSS.md) 的无截断 \(U_0\) 版本和 §3 的两次 Hilbert–Schmidt 估计给
\[
 \limsup_{h\downarrow0}\ h\log\int
 \exp\left\{\sum_{i=0}^{J-1}
    \left(\frac{\langle v_i,X_{k_{i+1}}-X_{k_i}\rangle}{h}
             -\frac{k_{i+1}-k_i}{2}|v_i|^2\right)
                +\sum_{j<n}(F(X_j)-F_0)\right\}d\nu_h\le0 .
\]
在保留序列沿一致收敛子列取极限时，指数乘 \(h\) 趋于
\[
 \sum_i\left(\langle v_i,\gamma(s_{i+1})-\gamma(s_i)\rangle
       -\tfrac12 T_0(s_{i+1}-s_i)|v_i|^2\right)
                    +T_0\int_0^1 D(\gamma(s))\,ds.
\]
这里 \(F\) 在一致小管内连续且平坦点上等于 \(F_0+D\)。对向量和分割取上确界正好给 \(\mathscr A(\gamma,g)\)，由分段常向量在 \(L^2\) 中稠密即可。

取任一实数 \(a<\inf_C\mathscr A\)。对保留路径落在 \(C\) 的每个子列极限，有一份确定分割和向量使刚才的量严格大于 \(a\)。这一严格不等式在该点某个一致邻域内对充分小 \(h\) 的保留路径同样成立，否则可取逼近该点的反例序列。全体子列极限紧，故只需有限组这样的邻域和测试，且它们覆盖充分小 \(h\) 下落在 \(C\) 的所有保留路径。对各组用上述指数矩，得到保留部分的上极限至多 \(-a\)。先取 \(M\) 使尾项比 \(-a\) 更小，再让 \(a\) 增大，得到闭集式。若没有此类极限，保留部分最终为空。

**下端与集中。** 对 \(O\) 内任一有限作用的 \((\gamma,g)\)，在实际时长 \(\tau_h\) 取 \(\Gamma_h(t)=\gamma(t/\tau_h)\)。用 [LOWER (W1)](../small-bridge81/LOWER.md) 的整条实际小管，含末规变球。管中路径的线性插值一致趋于 \(\gamma\)，末规变趋于 \(g\)，且 \(\mathcal A(\Gamma_h)\to\mathscr A(\gamma,g)\)。故给出开集式。速率函数的紧子水平集由动能上界、一致紧性与导数弱下半连续性得到。

特别地，若若干指定时刻的表值与末规变所成的向量要求落入一份开集，且它包含全部极小路的相应向量，则真概率违反这些条件的概率至多 \(e^{-c/h}\)，\(c>0\) 可依开集。只要这些格时刻的相对位置趋于指定时刻，同一结论成立，因为上面的紧性论证对移动取值也成立。还可对包含极小路集合的任一一致开邻域使用同一结论。若只关心规不变量，可对原表上的连续观测取推送。
