# 给定真实原场的一步导数，以及沿 backTo 相加

采用 [SOURCE](SOURCE.md) 的原一步核及其真实历史。[FRAME](FRAME.md) 的 \(M\) 作用于给定输入的可动细边子集 \(I\)。用 [SECOND (224)](SECOND.md) 取
\[
            d_*^2=\frac{1+\Delta}{L^2},\qquad
                     \|MP_I\|^2\le d_*^2 .
\]
在仅有半宽 \(5H\) 的小规时，也可用该文的一阶费用。以下 \(F(V)\) 是任一有界规范不变 Borel 读数，可读全部粗格。复值时平方为模平方，按实部、虚部分别推导。令
\[
              B(U)=E[F(V)\mid U],\qquad D(U)=\operatorname{Var}(F(V)\mid U).
\]
不假设 \(V\) 的边缘是另一个 Wilson 律。

## 1　任意粗读数的一步界

在给定的细场上有
\[
          \boxed{\quad \|P_I\nabla B(U)\|^2
                    \le d_*^2\,\kappa\,D(U),\qquad
                              \kappa=b_0\beta_{\rm fine} .\quad}     \tag{231}
\]
这里及以下 \(I\) 可按 \(U\) 选。导数是逐个可动坐标的实际导数，在当前落入严格光滑分支的邻域计算，未对 \(I\) 的指示求导。

证明取一条原方向 \(u=P_I u\)。按 [FRAME §4](FRAME.md)，给定输入后，受影响的站点及粗键标签的概率为常量，实际预测不读其随机标签。其他位置的预测和标签权沿 \(u\) 固定。可先固定整份标签，后对预测 \(Q\) 的乘积噪声积分求导，未改变条件标签的联合律。扣去站点运动只在每个粗站点完整地扣一次。具体地，将预测 \(Q_b\) 改为 \(g_s Q_b g_t^{-1}\) 时可将各噪声 \(n_b\) 同时变成 \(g_s n_b g_s^{-1}\)，保持乘积噪声律，输出只是规范变换。故任意规范不变 \(F\) 的期望不变，对原方向导数可用 (221) 的 \(M u\)。含该扣项的键仍全在光滑确定分支。

对每根粗边 \(b\)，记 \(S_b=\kappa\Pi(n_b-I)\)。按 \(\dot Q_b Q_b^{-1}=v\)，固定输出时 \(\dot n_b=-n_b v\)，故对数密度的导数为 \(\langle S_b,v\rangle\)。于是
\[
             D_u B=E\left[(F-B)\sum_b\langle S_b,(M u)_b\rangle
                                                    \ \middle|\ U\right].
                                                                    \tag{232}
\]
对于给定标签和 \(U\)，各 \(S_b\) 独立且均值零，协方差上端为 \(\kappa I\)。确实对 \(Q_b\mapsto e^{hv} Q_b\)，归一密度积分两次求导给
\[
 E\langle S_b,v\rangle^2
          =\kappa E\,\partial_h^2 s_G(n_b e^{-h v})\big|_{h=0}
          \le \kappa |v|^2,
\]
最后由 \(-v^2\) 为半正定 Hermitian 矩阵和 \(n_b\) 酉得到。该式含噪声的真实标度。Cauchy 后取方向上确界给 (231)。中间只用了**给定标签**之后各键的独立噪声，未对粗场边缘、重叠预测或不同历史层作独立假设。

应用于 [SOURCE (217)](SOURCE.md) 的同一联合历史，逐层可得
\[
  \boxed{\quad
   \sum_{j=k+1}^N
       \frac{L_j^2}{(1+\Delta_j)b_0\beta_{N,p}(j)}
                    E\|P_{I_j}\nabla B_j\|^2
                      \le E|B_k|^2-E|B_N|^2 .
        \quad}                                                      \tag{233}
\]
可省略任意层，阈值、可动边几何按层选取。分母中的 \(\beta_{N,p}(j)\) 为 [History 的真实带宽](SOURCE.md)，沿该轨迹严格为正。式 (233) 没有要求每层的 \(I_j\) 都覆盖大多数边。只在最细一步，按 [LOG](LOG.md) 和 [SOURCE (216)](SOURCE.md)，取
\[
      r_g=\lfloor\sqrt\beta\,\ell^{-q}\rfloor,\qquad
                    a=C\ell^2/\sqrt\beta,\qquad 5<q<6 ,
\]
可令任意固定幂数目的确定细边同时可动，失效概率 \(\le e^{-c\ell^2}\)。此处 \(H/r_g\to0,\ J^4 L a=o(1)\)，有
\(\Delta_N\le C[J^8 L^2\ell^4/\beta+J^2L^2\ell^{2q}/\beta]\)。
这个概率结论不在未证明的中间层直接套用。

## 2　下一层不处处正则时的精确分离

若 \(F\) 在每根粗边 \(b\) 的某个开集上沿该边光滑，可选局部实截断 \(0\le\tau_b(V)\le1\)，支撑闭包在相应开集内，并使 \(\tau_b F\) 沿此边可分部积分。允许 \(\tau_b=0\) 恒成立。实际采用下一步局部小分支时，可在有限盒上用 [GAUGE (167)](../bulk-box60/GAUGE.md) 的小 Coulomb 规截断，或用下节的有限维距离截断。固定 \(U\) 和各标签，在粗边噪声的坐标中定义
\[
      \langle D_b^Q f,v\rangle
           =\left.\partial_h f(\ldots,n_b e^{h v}Q_b,\ldots)\right|_{h=0}.
\]
这是原输出左乘方向 \(\operatorname{Ad}_{n_b}v\)，等价于右乘 \(\operatorname{Ad}_{Q_b^{-1}}v\)，保持概率 Haar，且 \(\|D_b^Q f\|=\|\nabla_b f\|\)。在 (232) 中分部积分一次得到
\[
 \begin{split}
    D_u B &= \sum_b\left\langle
      E[\tau_b D_b^Q F+(F-B)R_b\mid U],\ (Mu)_b\right\rangle ,\\
             R_b&=(1-\tau_b) S_b+D_b^Q\tau_b .
 \end{split}                                                        \tag{234}
\]
式中只计可能带非零 \((Mu)_b\) 的确定响应键。正号可由
\(E[S_b\tau_b F]=E[D_b^Q(\tau_b F)]\) 核实，且
\[
      E[R_b\mid U,\text{全部标签},(V_{b'})_{b'\ne b}]=0 .
\]
因此 \(E[R_b R_{b'}^*\mid U]=0\)，除非 \(b=b'\) 或两个截断在各自读取域内**相互**包含对方的边。确实只要 \(R_{b'}\) 不读 \(V_b\)，就可以先积分 \(V_b\)。在固定标签之后，其他噪声的条件律不变。

令 \(K_0\) 为每个键及其互读键总数的上界，\(p_b(U)=\Pr(\tau_b\ne1\mid U)\)，取 \(C_\tau\) 为 \(\|D_b^Q\tau_b\|_\infty\) 的共同上端。则任意确定系数表 \(w_b\) 有
\[
 E\left[\left|\sum_b\langle R_b,w_b\rangle\right|^2\middle| U\right]
             \le C_G K_0(\kappa^2+C_\tau^2)
                               \sum_b p_b(U)|w_b|^2 .              \tag{235}
\]
因为在 \(\tau_b=1\) 处导数为零，先估每个二次矩，再对真正可能非零的交叉项用两次平方和即可。此处的 \(K_0\) 对半宽 \(h\) 的局部截断至多 \(C(1+h)^4\)，与全图顶点数无关。

令 \(O(I)\) 为可能响应的粗键集，定义
\[
          \mathcal R(U)=C_G K_0(\kappa^2+C_\tau^2)\max_{b\in O(I)}p_b(U),
\]
空集取零。由 (234)–(235) 及方向上确界，
\[
 \boxed{\quad
 \|P_I\nabla B(U)\|
   \le d_*\left[
       \left(E\!\left[\sum_{b\in O(I)}\tau_b^2|\nabla_b F|^2
                                          \,\middle|\, U\right]\right)^{1/2}
                    +\sqrt{\mathcal R(U)D(U)}
                                    \right].
 \quad}                                                            \tag{236}
\]
这是把下一层正则部分的导数按 Jensen 传回的确定性费用。若只关心少量输出方向，宜在 (235) 中保留各 \(p_b\)，用 \(w=Mu\)，不做最大值放宽。没有以不连续坏集指示乘 \(F\) 再形式求导。对整个输入 \(F\) 完全缺乏光滑性时直接用 (231) 即可。

## 3　局部截断的一种选择

在下一步半宽 \(r'_g\) 的盒内设 \(d_b(V)\) 为所有局部顶点框架下，全部盒内边到单位元距离的最大值的最小值。紧性保证极小值存在。它只读当地边且对每根边是 \(1\)-Lipschitz，包括按双侧不变 Riemann 度量的弧长。固定 \(a'>0\)，取分段线性函数在 \(d_b\le a'/3\) 为一、在 \(d_b\ge 2a'/3\) 为零，中间线性。可在该有限个边的乘积群上作小半径光滑卷积，每根边的扰动半径不超过 \(a'/12\)。因原函数对每边的 Lipschitz 常数至多 \(3/a'\)，双侧等距，卷积后 \(C_\tau\le 3/a'\)，且
\[
 \tau_b=1\quad(d_b\le a'/4),\qquad
             \operatorname{supp}\tau_b\subset\{d_b\le 3a'/4\}.
\]
逐边独立共轭不变的光滑卷积核还保持规范不变性。若 \(F\) 是下一步真实回拉且相应小规参数满足 [FRAME §4](FRAME.md)，则在此支撑上沿 \(b\) 光滑。有限格上有界且导数可积分，因为 (231) 在下一步对这根可动边有一致上端。可以同一组阈值把所有 \(\tau_b\ne0\) 位置纳入下一步的 \(I'\)。

## 4　沿同一历史递推

逐层令 \(G_j=(E\|P_{I_j}\nabla B_j\|^2)^{1/2}\)，
\(d_j=\sqrt{1+\Delta_j}/L_j\)，
\(E_j=(E[\mathcal R_j(U_j)D_j(U_j)])^{1/2}\)。
若第 \(j\) 步的输出截断只在下一层相应 \(I_{j-1}\) 上非零，则真实条件 Jensen、塔性质和 (236) 给
\[
                  G_j\le d_j (G_{j-1}+E_j).
\]
写 \(a_j^{\rm phys}\) 为真实物理格距，故 \(a_{j-1}^{\rm phys}=L_j a_j^{\rm phys}\)。从任意可用起层 \(h\) 展开得
\[
 \frac{G_N}{a_N^{\rm phys}}\le
     \left(\prod_{j=h+1}^N\sqrt{1+\Delta_j}\right)
                        \frac{G_h}{a_h^{\rm phys}}
       +\sum_{l=h+1}^N
            \left(\prod_{j=l}^N\sqrt{1+\Delta_j}\right)
                                    \frac{E_l}{a_{l-1}^{\rm phys}}. \tag{237}
\]
起层可直接用 (231)，无需对固定层的 Borel 函数本身求导。式 (237) 是确定的递推式。当前没有给出所有真实历史层的 \(\sum\Delta_j\) 一致上端，也没有把失正则残余 \(E_l/a_{l-1}^{\rm phys}\) 消去。仅以小于任意 \(\beta^{-P}\) 的最细层坏事件概率，无法支付逆物理格距的指数费用。
