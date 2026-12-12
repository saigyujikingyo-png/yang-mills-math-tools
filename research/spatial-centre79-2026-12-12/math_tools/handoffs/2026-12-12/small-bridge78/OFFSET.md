# 依次去掉常量和线性面偏置

本页给出两种可独立使用的比较。连续型比较导出任意紧子代数的慢能量密度单调。离散核比较允许每个格步两端的偏置和电平移都随外部变量不同。它们不要求偏置本身小。

以下在固定紧半单实李代数 \(\mathfrak k\) 上用固定不变度量，以 \(x=(x_1,x_2,x_3)\in\mathfrak k^3\) 表三份独立变量。令
\[
 \begin{split}
 F_{ij}(x_i,x_j)&=[x_i,x_j]+A_{ij}x_i+D_{ij}x_j+B_{ij},\qquad i<j,\\
 Q_F(x)&=\tfrac12\sum_{i<j}|F_{ij}(x_i,x_j)|^2,\qquad
 Q(x)=\tfrac12\sum_{i<j}|[x_i,x_j]|^2 .
 \end{split}                                                       \tag{O1}
\]
其中 \(A_{ij},D_{ij}\) 是任意实线性映射，\(B_{ij}\in\mathfrak k\)。它们可依赖独立的外参数。记 \(E_{\mathfrak k}=\inf\sigma(-\Delta/2+Q)\)。

## 1　连续型

对所有 (O1)，
\[
                      -\Delta/2+Q_F\succeq E_{\mathfrak k}.          \tag{O2}
\]
在任何一步选一个坐标 \(x_l\)，对每张含 \(l\) 的面暂将它的表达式写成
\(M(x_j)x_l+b(x_j)\)，其中 \(x_j\) 为此面的另一个坐标。令 \(F'\) 为把这些面的 \(b\) 置零，其余面保留的表达式。

对 \(x_l\) 作酉 Fourier 变换，原面项在变换后波 \(v\) 上给
\(\|\mathrm i M(x_j)\nabla_{\zeta_l}v+b(x_j)v\|_2^2\)。逐分量用
\(\big|D(|v|)\big|\le |(\mathrm iD+b)v|\)，参见 [ORDER §3](ORDER.md)，将其下控到去掉 \(b\) 后的式子在 \(|v|\) 上的值。其余坐标的梯度也可取模，\(|\zeta_l|^2\) 及其他面乘子不变。故原型在单位波上的值至少为新型在逆变换 \(\mathcal F_l^{-1}|v|\) 上的值。先取紧支光滑波，再用型闭包即可得谱底比较。依次处理 \(l=1,2,3\)，每一张面在第一次被处理后只剩含当前坐标的项，在第二次后只剩双线性括号，证明 (O2)。

特别地，即使三个 \(B_{ij}\) 全部非零，改变一次 Fourier 坐标后再去掉下一组偏置仍有效。这里每一次均对新的型重新作比较。

## 2　简单群中的子代数比较

[ORDER (D6)](ORDER.md) 用三张面同时带常量偏置的版本证明了更一般的比较。对简单 \(\mathfrak g\) 中任意非零紧子代数 \(\mathfrak k\)，度量取限制内积，
\[
      E_{\mathfrak k}/\dim\mathfrak k\le E_{\mathfrak g}/\dim\mathfrak g .
                                                                    \tag{O3}
\]
真子代数时严格。该证明只需完整三元组上的二次型和伴随平均。

## 3　原格时间上的离散比较

记 \(G_\sigma(x-y)=(2\pi\sigma)^{-m/2}\exp(-|x-y|^2/(2\sigma))\)，其中 \(m=3\dim\mathfrak k\)。对 \(\sigma,\tau>0\)，令
\[
 K(x,y)=e^{-\tau Q_{F^-}(x)/2}
                   G_\sigma(x-y-d)\,e^{-\tau Q_{F^+}(y)/2},\qquad
 A_{\sigma,\tau}=e^{-\tau Q/2}e^{\sigma\Delta/2}e^{-\tau Q/2}.        \tag{O4}
\]
\(F^\pm\) 可取两套不同的 (O1)，\(d\in\mathfrak k^3\) 任意。允许每步同时有外部变量 \(p,p'\)，核为 \(k_j(p,p')K_j(x,y;p,p')\)。要求 \(k_j\) 非负，给出有界的 \(L^2\) 核算子。每端偏置及平移 \(d\) 可逐步依赖 \(p,p'\)，但 \(\sigma_j,\tau_j\) 在每一步固定。记整体核为 \(\mathcal K_j\)。则
\[
 \boxed{\displaystyle
 \|\mathcal K_1\cdots\mathcal K_n\|
    \le \|k_1\cdots k_n\|\,
              \|A_{\sigma_1,\tau_1}\cdots A_{\sigma_n,\tau_n}\| .}      \tag{O5}
\]
任何在原变量下把各步逐点减小的非负截断也满足 (O5)。须先用正核比较去掉这些截断，随后才到 Fourier 侧。

证明。只对 \(x_l\) 作 Fourier 变换，仍将每张含 \(l\) 的面写成 \(M(x_j)x_l+b(x_j)\)。其磁半权有精确表示
\[
 e^{-\tau|M x_l+b|^2/4}
        =\int e^{\mathrm i\langle\theta,b\rangle}
              e^{\mathrm i\langle M^*\theta,x_l\rangle}
                       \,d{\mathcal N}_{0,(\tau/2)I}(\theta).
\]
所以在部分 Fourier 侧是带相位的平移平均。去掉相位后的算子逐点支配原结果的绝对值，且正好是 \(b=0\) 后的变换。其他面仍为正乘子。电步在同一变换下沿第 \(l\) 坐标给乘子
\(e^{-\sigma|\zeta_l|^2/2} e^{-\mathrm i\langle\zeta_l,d_l\rangle}\)，其他坐标仍为正核。去掉这个相位后恰为 \(d_l=0\) 的电步。上述处理可对固定 \(p,p'\) 进行，再对外部正核积分。故每个变换后的步均由去偏置后的同一变换下的保正算子支配。逐步取模即可比较整个乘积。回到原坐标重取算子范数，依次用完 \(l=1,2,3\)，剩下的乘积为两个独立乘积的张量积，得到 (O5)。整个过程保持外部核的乘积，无须取单步范数的乘积。

## 4　无偏置的全空间范数

由 \(x=(\sigma/\tau)^{1/6}u\) 的酉伸缩，(O4) 的 \(A_{\sigma,\tau}\) 与 \(A_{\epsilon,\epsilon}\) 等谱，\(\epsilon=\sigma^{2/3}\tau^{1/3}\)。对固定半单代数
\[
             -\log\|A_{\epsilon,\epsilon}\|
                      =\epsilon E_{\mathfrak k}+O(\epsilon^3).        \tag{O6}
\]
若有中心，自由卷积范数为一，剥去后仍成立。这里没有半径截断，故可以直接接在 (O5) 之后。

写 \(A=A_{\epsilon,\epsilon}\)。对每个方向 \(i\) 选择一个 \(j\ne i\)。冻结 \(x_i\)，仅保留 \(x_j\) 的热卷积与 \(ij\) 单面磁价，则由 [第 71 轮 OSCILLATOR §2](../small-valley71/OSCILLATOR.md) 的一维振子公式，有
\[
 \langle f,A f\rangle
    \le\int e^{-\omega(c\epsilon^2 |x_i|^2)/2}|f(x)|^2\,dx,\qquad
                     \omega(v)=2\operatorname{arsinh}(\sqrt v/2).
                                                                    \tag{O7}
\]
确实先以 \(|f|\) 代替 \(f\)，去掉其他磁价。其余坐标的热卷积与 \(x_j\) 热步对易，均在 \([0,I]\) 中，可由恒等算子代替。单面势的最大振频至少为 \(c'|x_i|\)，因为 \(\operatorname{ad}\) 在半单代数上单射。保留该本征方向的范数便足够。三式平均得 \(1-A\succeq c\min(1,\epsilon|x|)\)。

固定 \(\epsilon>0\) 时，\(A\) 还紧。把外球 \(|x|>R\) 上的 \(f\) 按模最大的方向分成三个不交分量，对 \(A^{1/2}f\) 用三角不等式和 (O7)，得外球压缩范数随 \(R\to\infty\) 趋零。由 \(A^2\preceq A\) 亦得单侧截尾范数趋零，内球压缩为 Hilbert–Schmidt。设 \(\lambda=\|A\|\)，取归一非负首态 \(f_\epsilon\)。

对连续基态 \(\varphi\) 有
\[
             \|A\varphi-e^{-\epsilon E_{\mathfrak k}}\varphi\|_2
                  \le C\epsilon^3 .
\]
在固定 Schwartz 函数上分别对两次势乘子与热乘子取二阶 Taylor，用非负实数上指数的余项界。热乘子在 Fourier 侧展开。按自右向左的次序逐个展开，尚未展开的左侧因子为收缩，有限项作用后仍为 Schwartz。一次项为 \(-H_{\mathfrak k}\)，二次项为 \(H_{\mathfrak k}^2/2\)，由对称排列直接相加得到。

特别 \(1-\lambda=O(\epsilon)\)。由 (O7)，\(f_\epsilon\) 在 \(\epsilon\to0\) 时具有一致的空间紧尾。置 \(g=e^{-\epsilon Q/2}f_\epsilon,\ v=e^{\epsilon\Delta/4}g\)。与 (Q5) 前同样的 Fourier 估计给
\[
 \|f_\epsilon-g\|^2+\|g-v\|^2\le1-\lambda,\qquad
                \tfrac\epsilon2\|\nabla v\|^2\le1-\lambda .
\]
故 \(f_\epsilon\) 沿趋零序列在 \(L^2\) 中预紧。所有极限均为非负单位向量，与处处正的 \(\varphi\) 内积严格为正。由预紧性 \(\langle f_\epsilon,\varphi\rangle\) 有一致正下界。把上面的二阶余项与 \(f_\epsilon\) 配对即得 (O6)。

(O5)–(O6) 允许处理逐面仅依赖本面两份慢变量的仿射误差。若偏置依赖另一份慢坐标，其他面的乘子在部分 Fourier 侧可失去保正性，需要额外处理。

