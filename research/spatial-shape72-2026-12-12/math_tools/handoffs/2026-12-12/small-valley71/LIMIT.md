# 离散型的紧性、扰动与谱极限

沿用 [OSCILLATOR (1)–(7)](OSCILLATOR.md)。令 \(\kappa\downarrow0\)，窗口 \(\Omega_\kappa\) 最终包含任一固定紧集，且 \(W_\kappa/\kappa\to Q\) 在每个紧集上一致。先在标量 \(L^2\) 上工作，窗口外以零延拓。记
\[
 \mathfrak h(f)=\frac12\|\nabla f\|_2^2+\int Q|f|^2,\qquad
 \mathcal D(\mathfrak h)=H^1\cap L^2(Q\,dx).
\]
这是闭非负型，关联算子为 \(H=-\Delta/2+Q\)。定义域外记其值为正无穷。紧支光滑函数为型核，先截尾再在有界区域卷积即可。

## 1　无扰动型的两个尾

对 \(g=M_\kappa f\)，有严格的能量分解
\[
 D_\kappa(f)=\int_{\Omega_\kappa}(1-e^{-W_\kappa})|f|^2
             +\int(1-e^{-\kappa|\xi|^2/2})|\widehat g(\xi)|^2\,d\xi .
                                                                    \tag{9}
\]
用酉 Fourier 变换。因 \((1-e^{-w/2})^2\le1-e^{-w}\)，\(\|f-g\|^2\) 至多为第一项。把 \((I-P_\kappa)^{1/2}\) 作用到 \(f=g+(f-g)\)，两项的范数平方分别不超过 (9) 的第二、第一项，所以
\[
 \int(1-e^{-\kappa|\xi|^2/2})|\widehat f|^2\le2D_\kappa(f).
                                                                    \tag{10}
\]
若 \(\|f_\kappa\|\le C,\ D_\kappa(f_\kappa)/\kappa\le C\)，由 (7)、(10) 有
\[
 \int_{|x|>R}|f_\kappa|^2\le C/(c_rR),\qquad
 \int_{|\xi|>R}|\widehat f_\kappa|^2
                     \le\frac{2C\kappa}{1-e^{-\kappa R^2/2}} .
\]
后式对固定 \(R\) 的上极限至多 \(4C/R^2\)。先固定两截断再放大，位置截断乘频率截断是 Hilbert–Schmidt 算子，故任意这样的列在 \(L^2\) 中预紧。此处要求 \(\kappa\to0\)，不主张固定步长的整个型单位球紧。

若 \(f_\kappa\to f\) 在 \(L^2\) 中，取实现下极限的有界能量子列，\(g_\kappa\to f\)。按 (9) 在固定位置球与固定 Fourier 球各自积分，两个乘子除以 \(\kappa\) 后各在该球上一致趋于 \(Q\) 与 \(|\xi|^2/2\)。再放大球得
\[
            \liminf_{\kappa\downarrow0} D_\kappa(f_\kappa)/\kappa
                         \ge\mathfrak h(f).                         \tag{11}
\]
若只知弱收敛，用预紧先转为强收敛。反向，任意固定 \(\varphi\in C_c^\infty\) 有 \(D_\kappa(\varphi)/\kappa\to\mathfrak h(\varphi)\)。确实在该支撑有 \(\|(1-M_\kappa)\varphi\|=O_\varphi(\kappa)\)，对第二项开根再除以 \(\sqrt\kappa\) 的影响至多 \(O_\varphi(\sqrt\kappa)\)。余下用 Fourier 支配收敛。没有使用 \(W_\kappa\) 的梯度。

## 2　负二次误差不能在固定比例吸收后就结束

允许一般有界自伴二次型 \(\widetilde D_\kappa\) 满足
\[
 \big|\widetilde D_\kappa(f)-D_\kappa(f)\big|
 \le \delta_\kappa D_\kappa(f)
    +B\kappa^2\int |x|^2|f|^2+\epsilon_\kappa\kappa\|f\|^2 ,
 \quad \delta_\kappa,\epsilon_\kappa\ge0,\quad
                  \delta_\kappa+\epsilon_\kappa\to0.                \tag{12}
\]
仅需下极限时只要求下端。\(B\) 可依赖固定 \(L\)，取窗口半径系数使
\[
                      \theta=Br/c_r<1 .
\]
在 (3) 的 Wilson 情形中，只要 \(B\) 在一个预定小管内有固定上端，即可再缩小 \(r\) 来满足。因为 \(\kappa|x|\le r\)，(7) 立刻给出
\[
 \widetilde D_\kappa(f)\ge
       (1-\delta_\kappa-\theta)D_\kappa(f)-\epsilon_\kappa\kappa\|f\|^2.
                                                                    \tag{13}
\]
这足以推出上节同样的预紧，但若只用 (13) 过限，会把主项损失固定比例。

取径向 \(\chi_R=\cos h_R,\ \eta_R=\sin h_R\)，其中 \(0\le h_R\le\pi/2\)，半径 \(R\) 内为零，\(2R\) 外为 \(\pi/2\)，\(\operatorname{Lip}(h_R)\le 2/R\)。对 \(p_\kappa\) 为原热核，以 \(g=M_\kappa f\) 有
\[
\begin{split}
 &D_\kappa(\chi_R f)+D_\kappa(\eta_R f)-D_\kappa(f)\\
 &=\tfrac12\iint p_\kappa(x-y)\operatorname{Re}\big(\overline{g(x)}g(y)\big)
       \big(|\chi_R(x)-\chi_R(y)|^2+|\eta_R(x)-\eta_R(y)|^2\big)\,dx\,dy .
\end{split}
\]
括号中的平方和不超过 \(4|x-y|^2/R^2\)，以平方均值放大交叉项，绝对值至多 \(2N\kappa\|f\|^2/R^2\)。把 (12) 的**下端**按此公式切分，位置乘法项按平方和一精确分开。外部项可由 (7) 吸收；内部项中 \(|x|\le2R\)。于是
\[
 \frac{\widetilde D_\kappa(f)}{\kappa}
 \ge (1-\delta_\kappa)\frac{D_\kappa(\chi_R f)}{\kappa}
         -(4B\kappa R^2+\epsilon_\kappa+2N/R^2)\|f\|^2.              \tag{14}
\]
先令 \(\kappa\to0\) 用 (11)，再令 \(R\to\infty\) 用 \(\chi_Rf\to f\) 及闭型下半连续性，得到
\[
        f_\kappa\rightharpoonup f\quad\Longrightarrow\quad
 \liminf\widetilde D_\kappa(f_\kappa)/\kappa\ge\mathfrak h(f).          \tag{15}
\]
这里没有对扰动算子本身假设局部性。对固定紧支试函数 (12) 的误差除以 \(\kappa\) 后趋零。用上节的型核及逐次对角选择给所有 \(f\in\mathcal D(\mathfrak h)\) 的强恢复列。

量词上的限制有实际作用。若误差常数在缩小管径时任意增长，或固定 \(Br^2>1\) 而不再缩管，不能只凭 (12) 推出此结论。例如在整球窗口取 \(\widetilde D=D-B\kappa^2|x|^2\) 的乘法扣减，试函数集中于 \(|x|\sim r'/\kappa,\ 1< B(r')^2,\ r'<r\)。因为 \(D\le I\)，商向负无穷发散。若另有真实 \(O(\kappa)\) 常数项，只能相应保留常数位移。

## 3　可以直接使用的核误差

记 \(s>0\) 固定。若一步自伴误差核的绝对值至多
\[
 C_L p_{s\kappa}(x-y)
 \{\kappa^2(|x|^2+|y|^2)+\kappa|x-y|^2+\kappa^{1+\alpha}\},
                  \qquad\alpha>0,
\]
则 (12) 可取 \(B=2C_L,\ \delta_\kappa=0\)，
\(\epsilon_\kappa=C_L(Ns\kappa^2+Ns\kappa+\kappa^\alpha)\)。
用 \(|f(x)f(y)|\le (|f(x)|^2+|f(y)|^2)/2\) 后将非负上端的 \(y\) 积分扩大到全空间，有
\(\int |y|^2p_{s\kappa}(x-y)dy=|x|^2+Ns\kappa\)。
同理，额外项 \(C_L\kappa^{1+\alpha}(|x|+|y|)p_{s\kappa}\) 只要把 \(\delta_\kappa\) 增加 \(2C_L\kappa^\alpha/c_r\)，\(\epsilon_\kappa\) 增加 \(C_L\sqrt{Ns}\kappa^{\alpha+1/2}\)。乘有固定次数的 \(|x-y|/\sqrt\kappa\) 多项式可把 \(s\) 改大后吸收。若仅知道某个下端的这种形式，则有紧性与 (15)，恢复列另需上端。

## 4　算子范数预解式与全局 Ad

令 \(J_\kappa\) 为零延拓，\(\widetilde H_\kappa\) 为 \(\widetilde D_\kappa/\kappa\) 在窗口上的自伴算子。由 (13)，充分小 \(\kappa\) 时下端大于 \(-1/2\)。在 (12) 双侧成立时
\[
 \left\|J_\kappa(\widetilde H_\kappa+1)^{-1}J_\kappa^*
                     -(H+1)^{-1}\right\|\longrightarrow0 .         \tag{16}
\]
确实，对任意有界 \(u_\kappa\rightharpoonup u\)，前一算子作用后的 \(f_\kappa\) 是
\(\widetilde D_\kappa(f)/\kappa+\|f\|^2-2\operatorname{Re}\langle u_\kappa,f\rangle\)
的极小者。与零比较和 (13) 给出范数及原 \(D_\kappa/\kappa\) 上端，故预紧。由 (15) 和强恢复列，各极限都等于 \((H+1)^{-1}u\)。极限预解式紧，见 [SPECTRUM 第 1 节](SPECTRUM.md)，故作用到 \(u_\kappa\) 也强收敛到该量。若 (16) 失败，取单位球内的反例列并抽弱收敛子列即矛盾。这也给任意固定有界能窗，在窗端避开 \(H\) 谱时的谱投影范数收敛，以及其中本征值逐个计重收敛。

若窗口、\(W_\kappa\) 及扰动均在
\((x_1,x_2,x_3)\mapsto(\operatorname{Ad}_h x_1,\operatorname{Ad}_h x_2,\operatorname{Ad}_h x_3)\)
下不变，则上述全部论证在全局 Ad 不变子空间上成立。径向切分保持该空间，紧支型核可对紧群作平均，零延拓和预解式亦与该平均相容。这个投影是三根李变量同时旋转。没有对三根变量各自另取一次规范商。

## 5　收缩的原场窗口

若实际窗口满足 \(\kappa|x|\le r_\kappa\le r\)，则 (12) 可用随 \(\kappa\) 变化的 \(B_\kappa\)，只需
\(\limsup B_\kappa r_\kappa<c_r\)。确实可在 (13) 用固定的 \(\theta\in(\limsup B_\kappa r_\kappa/c_r,1)\)。由窗口最终包含每个紧集，\(r_\kappa/\kappa\to\infty\)，故 (14) 内 \(B_\kappa\kappa\to0\)。SPECTRUM 第 4 节的负谱上端此时用 \(B_\kappa r_\kappa^2\le \theta c_r r\) 即可。协方差若在 \((1\pm o(1))\kappa I\) 之间，原热核能源乘子 \(1-e^{-s}\) 的凹性在两侧只付 \(\delta_\kappa=o(1)\)。

例如 \(4\le L_i\le L\le\beta^{1/100}\)，取 \(R_*=\beta^{-1/4}\)，窗口
\(\Omega_\beta=\{x:\sqrt V\kappa|x|<R_*\}\)。有 \(r_\kappa=R_*/\sqrt V\to0\)，窗口半径
\[
 \frac{r_\kappa}{\kappa}=\beta^{1/12}V^{-1/6}
          \ge\beta^{47/600}\ge\kappa^{-1/5}\qquad(\beta>1).
\]
因此任一固定小 \(r\) 可用于 (3)、(7)，同时满足 [AGMON 第 2 节](AGMON.md) 要求的内球。本包低模结论不要求 \(L_i\) 之比有界。
