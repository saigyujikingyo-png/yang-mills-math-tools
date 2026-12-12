# 连续谱底、热迹尾和低模步长

以下分别在全标量空间与全局 Ad 不变子空间成立。取 [OSCILLATOR](OSCILLATOR.md) 的 \(N=3d,\ \gamma>0,\ H=-\Delta/2+Q\)。连续本征值按重数从 \(E_0\) 起排。选择不变子空间时，相同的记号指该空间内的谱。

## 1　紧预解式和谱底单重

对冻结一根 \(X=xu\)，其余为 \(Y,Z\) 的分解，令
\[
 H_u=-\frac12(\Delta_Y+\Delta_Z)
          +\frac12(|[X,Y]|^2+|[X,Z]|^2).
\]
由一维的配方恒等式
\(\int |f'+s q f|^2=\int (|f'|^2+s^2 q^2|f|^2)-s\int |f|^2\)，
对每个 \(X\) 有 \(H_u\succeq\sum_j s_j(X)\ge\sqrt2\gamma|X|\)。这里有两份活动方向。对 \(u\) 均匀取平均，动能与势能都只取到原来的 \(2/3\)。势能项可将
\(|[X,Y]|^2+|[X,Z]|^2\) 写为 \(\sum_i |[xu,x_i]|^2\) 再平均。由 [OSCILLATOR 第 4 节](OSCILLATOR.md) 的三指标球平均 \(E_u|xu|\ge |x|/2\)，得
\[
                  H\succeq \frac{3\sqrt2}{4}\gamma |x| .            \tag{17}
\]
所有配方先在紧支光滑函数上，随后用型闭包。型上端同时控制位置一阶矩与 Fourier 二阶矩，故型单位球紧嵌入 \(L^2\)，预解式紧。底部为严格正的本征值，因为 (17) 的核为零。

给出单重性的局部证明。基态极小者可取实值，取绝对值不会增加型。极小者及其绝对值都满足 \(\Delta f=2(Q-E_0)f\) 的弱方程，均在局部光滑。确实用两个嵌套紧支截断，乘截断后右端与一阶导数均局部平方可积，由 Fourier 估计得局部二阶，再逐次提高阶数。对非负解在一处零点作球面平均 \(m(r)\)，有 \(m(0)=m'(0)=0\) 与
\((r^{N-1}m')'\le C r^{N-1}m\) 于一固定小球。积分两次得
\(\sup_{[0,R]}m\le (CR^2/(2N))\sup_{[0,R]}m\)，故零集开且闭。非零的非负解必处处正。于是每个实基态都没有零点，不可能同时存在两个正交的实基态。正的单位基态在全局 Ad 和三指标正交变换下都不变。故限制到全局 Ad 不变子空间时谱底仍为该值且单重，两个空间分别有 \(E_1>E_0\)，不要求两个第一激发能相同。

未扰动的 \(A_\kappa\) 在有限窗口上为紧正算子。若 \(W_\kappa\) 在窗口内几乎处处有限，其核几乎处处严格正，故最高本征值亦单重，理由是对本征向量取绝对值后 Rayleigh 商不降，等号须常相位，非负最高本征向量由核积分几乎处处正。对于只满足型比较的自伴扰动，底部单重由 [LIMIT (16)](LIMIT.md) 在充分小 \(\kappa\) 时给出，不据此断言逐点正性。

## 2　可核对的谱底区间

对紧支归一实试函数，令 \(R=\int |x||f|^2\)。以 \(x/|x|\) 作分部积分得
\[
      2\|\nabla f\|\ge(N-1)\int |x|^{-1}|f|^2\ge(N-1)/R .
\]
可先在原点外挖球，边界项趋零。把一半动能按此式支付，另一半动能配全部势能用 (17)，由振子配方知系数再乘 \(1/\sqrt2\)，所以
\[
 E_0\ge\inf_{R>0}\left\{\frac{(N-1)^2}{16R^2}
                        +\frac{3\gamma}{4}R\right\}
       =3\left[\frac{9(N-1)^2\gamma^2}{1024}\right]^{1/3}.            \tag{18}
\]
若李代数简单，用归一高斯 \(f(x)=(\alpha/\pi)^{N/4}e^{-\alpha|x|^2/2}\)，两项为 \(3d\alpha/4\) 与 \(3d\gamma^2/(8\alpha^2)\)。因为任意不同 \(i,j\) 的期望交换子范数平方是 \(d\gamma^2/(4\alpha^2)\)。取 \(\alpha=\gamma^{2/3}\)，
\[
                         E_0\le (9d/8)\gamma^{2/3}.                 \tag{19}
\]
基本 \(SU(2)\) 用二维归一实迹，正交基的非平凡括号长度为二，\(d=3,\ \gamma^2=8\)。于是 \(3(9/2)^{1/3}\le E_0\le 27/4\)。这些是首值区间，第一激发差的正性使用上一节的单重和离散谱。

## 3　不以窗口体积付低谱计数

记 \(N_\kappa(E)\) 为未扰动 \((I-A_\kappa)/\kappa\) 不超过 \(E\) 的谱维数。对 \(0<E\le1/(8\kappa)\) 有
\[
    N_\kappa(E)
       \ \le\
 \frac{9\,\operatorname{vol}(\mathbb B^N_1)^2}{(2\pi)^N}
        \left(\frac{8\sqrt{32}}{c_r}\right)^N E^{3N/2}.              \tag{20}
\]
事实上相应谱空间每个单位向量在位置半径 \(8E/c_r\) 外的质量至多 \(1/8\)。由 [LIMIT (10)](LIMIT.md)，在频率半径 \(\sqrt{32E}\) 外的质量至多
\[
          \frac{2\kappa E}{1-e^{-16\kappa E}}
             \le\frac1{4(1-e^{-2})}<\frac13 .
\]
分式在正半轴递增。故依次截频率、位置后，范数至少
\(\sqrt{7/8}-1/\sqrt3>1/3\)。两个截断的乘积的 Hilbert–Schmidt 范数平方恰为两个球体积乘积除以 \((2\pi)^N\)。对谱空间正交系求和即得。由 (16) 可在 \(E+\epsilon\) 取连续谱极限，再令 \(\epsilon\downarrow0\)，得 \(H\) 的同一计数上端。

高能端则直接使用
\[
 \operatorname{Tr}A_\kappa
    =(2\pi\kappa)^{-N/2}\int_{\Omega_\kappa} e^{-W_\kappa}
    \le C_r\kappa^{-3N/2}.                                         \tag{21}
\]
此处可把 \(A_\kappa\) 写为 \(P_{\kappa/2}M_\kappa\) 的 Gram 算子，计算该算子的平方核积分。若 \(m\ge1\)，超过 (20) 上限的部分在 \(\operatorname{Tr}A_\kappa^m\) 中至多付
\(C_r \kappa^{-3N/2}(7/8)^{m-1}\)。余下按
\((1-\kappa E)^m\le e^{-m\kappa E}\) 对 (20) 分部积分，得
\[
                     \operatorname{Tr}A_\kappa^m\le C(m\kappa)^{-9d/2}.
                                                                    \tag{22}
\]
这里常数允许依赖窗口半径系数 \(r\)、代数和 \(a\)，但不含增长的步数。

## 4　热算子和有号核误差

令 \(\widetilde A_\kappa=I-\kappa\widetilde H_\kappa\) 在窗口上作用。先只要求 [LIMIT (12)](LIMIT.md) 的双侧比较及 \(Br<c_r\)。对于最高的任意固定个本征值，(16) 给
\[
 \lambda_{\kappa,j}=1-\kappa E_j+o(\kappa),\qquad
 \frac1\kappa\log(\lambda_{\kappa,0}/\lambda_{\kappa,1})\to E_1-E_0>0 .
                                                                    \tag{23}
\]
这些本征值的编号从零开始。投影到全局 Ad 不变空间须始终在该空间编号。

若还满足
\[
       \widetilde A_\kappa=\widetilde A_\kappa^*,\qquad
       \|\widetilde A_\kappa\|_{\rm HS}^2\le C\kappa^{-p}
                             \quad\text{某固定 }p<\infty,           \tag{24}
\]
则对每个 \(t_0>0\)，有
\[
\begin{split}
 \sup_{t\ge t_0}\|J_\kappa\widetilde A_\kappa^{\lfloor t/\kappa\rfloor}
              J_\kappa^*- e^{-tH}\|_1&\to0,\\
 \sup_{t\ge t_0}\|J_\kappa(\widetilde A_\kappa/\lambda_{\kappa,0})^{\lfloor t/\kappa\rfloor}
              J_\kappa^*- e^{-t(H-E_0)}\|_1&\to0 .
\end{split}                                                        \tag{25}
\]
这里 \(J_\kappa\) 为零延拓，下标一是迹范数。(24) 由 (21) 对原步成立。对 LIMIT 第 3 节列出的具体核误差也成立，直接平方积分，每个热核的平方支付 \(C\kappa^{-N/2}\)，窗口体积至多 \(C\kappa^{-N}\)，其余多项式按高斯矩估计。仅有型比较时不作迹类结论，例如乘法扰动可能保留恒等算子的非紧部分。

证明取 \(\iota=(1-Br/c_r)/2>0\)。由 (13)，充分小步长时
\(\widetilde H_\kappa\succeq\iota(I-A_\kappa)/\kappa-\epsilon_\kappa I\)。故 \(0<E\le\iota/(16\kappa)\) 的计数至多是 (20) 在 \((E+\epsilon_\kappa)/\iota\) 的右端，因而被 \(C(1+E)^{3N/2}\) 支配。更高处的正本征值满足 \(\lambda\le1-\iota/16\)。另外由 (12)、\(0\preceq D_\kappa\preceq I\) 的型意义及 \(\kappa|x|\le r\)，
\[
              \widetilde A_\kappa\succeq
                  -(\delta_\kappa+Br^2+\epsilon_\kappa\kappa)I .
\]
因为 \(Br^2< c_r r=\phi(r)<1\)，全部负值和上述高能正值的绝对值，在除以或不除以 \(\lambda_{\kappa,0}\) 两种情况下最终都小于同一个固定 \(q<1\)。据 (24)，它们在 (25) 任一热幂中按绝对值求和至多
\(C\kappa^{-p}q^{\lfloor t_0/\kappa\rfloor-2}\to0\)。

在计数上端覆盖的部分，写 \(\mu=(1-\lambda)/\kappa\)。归一后有
\(\lambda/\lambda_{\kappa,0}\le e^{-\kappa(\mu-\mu_{\kappa,0})}\)
因为充分小步长下 \(0<\lambda_{\kappa,0}<1\)。不归一则用 \(e^{-\kappa\mu}\)。当 \(\mu\) 大于一个固定阈值，统一以 \(e^{-t_0\mu/4}\) 求和，利用多项式计数，阈值放大后两种尾同时消失。最后固定有界窗，端点避开 \(H\) 的谱。(16) 给各有限重谱簇的投影范数收敛，从而也是迹范数收敛。簇内各步长的负对数除以 \(\kappa\) 趋于同一个 \(E_j\)，归一时为 \(E_j-E_0\)。正速率上指数函数对 \(t\ge t_0\) 一致收敛，归一首簇恒为单个数一。这证明 (25)。

## 5　中心和真实适用范围

若李代数有非零中心，取中心单位向量 \(Z\)，在 \((\kappa^{-1/2}Z,0,0)\) 附近平移一固定光滑径向单位函数。该列在任一整球窗口内最终可用，且保持全局 Ad 不变。若 \(W_\kappa=\kappa Q\) 或为 (3) 的原交换子势，中心平移使势不变，卷积也平移不变，故 \(D_\kappa/\kappa\) 有界。该列不预紧，(7) 的位置一阶矩下端失败。故紧连通的正维阿贝尔群不能套用本页的谱结论。

全部结论只针对指定标量窗口。固定 \(L\) 时 \(\kappa=(\beta V)^{-1/3}\)，所以 (23) 的**单个格步**负对数差为 \(\kappa(E_1-E_0)+o(\kappa)\)。尚须在完整 Wilson 转移中排除其他井、非零模、中心扇区和边界漏出对最高几项的干扰，才能给完整格谱同样的断言。
