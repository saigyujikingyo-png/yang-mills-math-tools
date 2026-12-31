# 一个短时差分的指数权和距离矩

2026-12-17，ZR29–41。沿 [ZR1–5](CURRENT.md)、[ZR25](RESERVE.md)。这里在单份原律估计**短**扩散时间内的作用变化，时间上限可以依预定的指数常数缩小。没有给 \(m_A\) 内的波动同样上端。

## 1　统一的热估计

在 \(U\) 上取光滑截断 \(y=\sqrt M\,\vartheta(Y/M)\)，\(\vartheta(z)=z\) 在 \(0\le z\le A_0+1\)，至 \(A_0+2\) 后常值。这里 \(M=V/256\)，\(A_0\) 为 [ZR8](CURRENT.md) 充分大的固定常数。因 \(|f|^2\le C Y\)，有 \(|D y|\le C\)。对任意预定 \(C_*>0\)，下文时长 \(0<s\le s_0\le1\) 取得充分小，所有常数均可依 \(C_*\) 和固定微分阶。用 \(H_1=D^*D+\mathcal M+2/\beta,\ \mathcal M=Df\) 的粗联络表示，\(D\) 在张量上为缩放协变微分。定义 \(\ell_{ij}=1+\operatorname{dist}(x(i),x(j))\)，对角元按一算。粗胞与细格的该距离可比。

先列两个估计。对固定中心 \(c\)，记 \(w_c=e^{C_*(y-c)^2}\)，\(w'_c=e^{C'_*(y-c)^2}\)，其中 \(C'_*\) 可预取 \(2C_*\) 再选 \(s_0\)。对单标量 \(P_s\) 或一形式 \(P_s^{(1)}\)，用 \(B_s\) 统记。任意固定 \(d\) 及 \(0<s\le s_0\)，
\[
 \sum_{r\le d}s^r \int w_c\sum_i k_i |D^r(B_sF)_i|^2\,d\rho
       \le C_d\int w'_c\sum_i k_i|F_i|^2\,d\rho .
 \tag{ZR29}
\]
标量 \(k=1\)，一形式可用 \(k_i=1\) 或 \(k_i=e^{-d(i,i_*)}\)，同边同权，\(d(i,i_*)\) 是粗胞距离。另有逐场
\[
 \sum_{r\le d}s^r |D^r B_s F|^2\le C_d P_s |F|^2,\qquad 0<s\le1 .
 \tag{ZR30}
\]
这也适用于额外 Hilbert 指标。

核对如下。令 \(F_t=B_tF\)。交换 \(D^r\) 与热方程，用 [OD7–10](../physical-order166/README.md) 的逐槽交换。对到 \(d\) 为止的每阶，在逐场总平方上有
\[
 (\partial_t+H)\sum_i k_i|D^r(F_t)_i|^2
 \le -2\sum_i k_i|D^{r+1}(F_t)_i|^2+
          C_d\sum_{l\le r,i}k_i|D^l(F_t)_i|^2 .
 \tag{ZR31}
\]
确实二阶以上的缩放 \(D^bY\) 只含固定同面槽，固定一槽到其余槽的算子范数有统一上端。曲率为同球 \(O(1/\beta)\)，其与漂移的积按 \(|f_i|\le C\sqrt\beta\) 收，曲率平行。乘 \(H_1\) 的矩阵势可把输出行移到共面的邻边，\(k\) 在这一步的比有界。用正系数 \(a_r t^r\) 求和，\(a_0=1,\ r a_r\le a_{r-1}/2\)，保留一份负导数平方。取 \(k_i=1\) 并用标量比较给 ZR30。积分时将权设为 \(\exp(B(t)(y-c)^2)\)。分部的交叉项用余下导数平方和 \(C B(t)^2(y-c)^2\) 支付，令 \(B(0)=2C_*,\ B'=-C B^2\) 即证 ZR29。所有加权式先在光滑对象上作，有限格取闭包。固定阶缩放右架字可由同胞槽的协变字线性组合控制。

## 2　有界速度的散度可承受固定高斯权

令 \(F_t^y=y-P_t y=\delta B_t^y,\ B_t^y=\int_0^t DP_v y\,dv\)。Hessian 下端给 \(|DP_t y|\le C\)，也可用 ZR31 的 \(r=1\) 标量式去掉零阶源，因为常数解梯度为零。因而
\[
 \|B_t^y\|_\infty\le Ct,\quad |D F_t^y|\le C,\qquad
 P_t\!\left[e^{C_*|y(\cdot)-y(U)|^2}\right]\!(U)
             \le C e^{2C_*|F_t^y(U)|^2}.
 \tag{ZR32}
\]
最后一式看从 \(U\) 出发的 \(P\) 扩散 \(U_v\)。\(P_{t-v}y(U_v)\) 是二次变差不超过 \(Ct\) 的连续鞅，故相对于 \(P_t y(U)\) 有统一的高斯尾 \(2e^{-u^2/(Ct)}\)，积分即可。用到的时间取够小。

任取 \(0\le t,u\le s_0\)，固定任意大 \(A\)，写 \(z^2=|F_t^y|^2+|F_u^y|^2,\ w=e^{A z^2}\)。对任意张量 \(v\)，同一组确定的行槽权也可乘入，分部给
\[
 \int w z^2 |v|^2
     \le C s_0\int w |v|^2+C s_0^2\int w |Dv|^2,\qquad
 \int w |v|^2\le C_A\|v\|^2+C_A s_0^2\int w |Dv|^2 .
 \tag{ZR33}
\]
确实每个 \(F^y\) 分出一份 \(\delta B^y\) 后移导数。打在另一份 \(F^y\) 上付 \(Cs_0\)，打在 \(w\) 上付 \(C A s_0 z^2\)，打在 \(v\) 上用一小份 \(z^2\) 及 \(C s_0^2|Dv|^2\)。吸收后得第一式。第二式把 \(z^2\le1\) 和补集分开。特别 \(\int w\le C_A\)。对固定 \(i\)，[SH12](../physical-shell169/DUAL.md) 用于 \(\sqrt w\,v\) 时
\[
 \int w |f_i v|^2\le C_A\int w (|v|^2+|Dv|^2).
 \tag{ZR34}
\]
权导数的平方按 ZR33 第一式。这里及以下省去的测度均为 \(d\rho\)。上端对每个指定 \(i\) 一致。对 \(f_i\) 的平方和不能直接把此式乘上总维数。

## 3　预解式梯度的加权距离矩

用 [ZR2](CURRENT.md)，\(B=H_1W\)，此处 \(B\) 表示一形式。由交织
\[
 B=m^{-1/2}D P_1 b-m^{-1}W,\qquad
 \sum_{r=0}^d\|D^r W\|_\infty\le C_d\sqrt m,\quad
 \sum_{r=0}^d\|D^r B\|_\infty\le C_d/\sqrt m .
 \tag{ZR35}
\]
因为 \((1+mH)^{-1}\) 为 Markov 收缩，直接用 ZR30 于标量。另有
\[
 \|W\|^2+\|DW\|^2+\sum_{ij}\ell_{ij}^2\|D_j W_i\|^2\le C .
 \tag{ZR36}
\]
前两项由 RT32，距离项由 [WF23–24](../physical-forms162/README.md) 对精确梯度直接取四条最小非零相位。具体地，\(D_jW_i=D_iW_j\)（协变槽），调相后外微分为相位差乘此 Hessian。一形式能量不小于外微分平方，正负相位平均后与原能量之差至多 \(C L^{-2}\|W\|^2\)，因为只在有限邻域移动的势上有相位差平方。未调相能量为 \(\|\delta W\|^2\le C/m\)。相位差平方和下端 \(c\,d(i,j)^2/L^2\)，而 \(m\ge L^2\)。

对任意预定 \(d\)，取 \(s_0\) 更小，有
\[
 \boxed{\quad
 \sum_{r=0}^d\int w |D^rW|^2+
 \sum_{r=0}^d\sum_{ij}\int w\,\ell_{ij}^2
                      |D^r(D_jW_i)|^2\le C_{A,d}.
 \quad} \tag{ZR37}
\]
为证，先对 \(H_1W=B\) 用 \(w W\) 测试。交叉项至多一半导数平方及 \(C_A\int w z^2|W|^2\)。由 ZR33 的两式，后项及势下端带来的 \(\int w|W|^2\) 可用小系数吸收，剩下 \(\|W\|^2+\int w |B|^2\le C\)。

再令 \(U_{ij}=D_jW_i\)，对 \(D H_1 W=D B\) 用 \(w\ell^2 U\) 测试。交换后主项 \(D^*D U\)，矩阵势各移动一个槽至共面边，权比固定。新增源 \((D_j\mathcal M)W\) 及曲率乘力的项仅在两槽同根或共面时出现，故其加权平方和至多 \(C\int w |W|^2\)。\(\int w|\ell D B|^2\le C L^2/m\) 由 ZR35。于是
\[
 \int w|\ell D U|^2\le C_A+C_A\int w(1+z^2)|\ell U|^2 .
 \tag{ZR38}
\]
对 \(\ell U\) 用 ZR33 两式及 ZR36，先得 ZR37 到这一阶。以后微分 \(U\) 的方程，两个原槽保持标记。微分矩阵时仍只把原槽移有界格距，低阶 \(W\) 单独出现时两个标记槽仍同根或共面。交换粗 Laplace 时漂移 Hessian 只对一个导数槽作用，曲率只连接同球。按 ZR31 同一逐槽界，\(\ell D^r U\) 的方程以 \(w\ell D^r U\) 测试后，新上端只有已控的各阶及 \(C_A\int w z^2|\ell D^r U|^2\)。ZR33 第一式足以吸收最后一项。右端 \(\ell D^{r+1}B\) 同 ZR35。这也核对了 [SH28](../physical-shell169/DUAL.md) 的距离矩升阶在本时长及权下可用。直接对 \(e^{Az^2/2}W\) 调相会失去 ZR36 的 \(L^{-2}\)，这里没有这样做。

## 4　给换位子留出一份可积的上端

令 \(a=a(W)\) 用 ZR13 前的粗胞力，向量及张量版 \(\mathscr G\) 对剩余指标合计。记
\[
 \begin{split}
 F_i&=1+\sum_k e^{-c d(i,k)}|f_k|^2,\\
 K_W&=1+|a|^2+|W|^2+\mathscr G(Da)+\mathscr G(Ha)\\
 &\hspace{9mm}
   +\sum_i F_i\left(L^2|B_i|^2+
                         \sum_j\ell_{ij}^2 |D_jW_i|^2\right) .
 \end{split} \tag{ZR39}
\]
\(c>0\) 可取任意固定小数。则有
\[
          \int e^{A(|F_t^y|^2+|F_u^y|^2)} K_W\,d\rho\le C_A ,
              \qquad 0\le t,u\le s_0 .
 \tag{ZR40}
\]
\(F_i\) 的两项用 ZR34、35、37，指数核行和有界。为核对 \(\mathscr G\)，用 [SH29 后](../physical-shell169/DUAL.md) 的四维锚点估计
\[
   \mathscr G(v)\le C\sum_x (1+d(x,x(j)))^2 |v_x|^2
 \tag{ZR41}
\]
于 \(D_j a\) 和 \(D D_j a\)。命中 \(f_i\) 的 \(D_j\) 只读同面槽，命中 \(W_i\) 的 \(D_j\) 则用 ZR37 的距离权。其余 \(f_i\) 乘子用 ZR34，于是 \(\int w(\mathscr G(Da)+\mathscr G(D^2a))\le C\)。最后对 \(K_*D a\) 逐行用 [OD7](../physical-order166/README.md) 的一次散度上端，先乘 \(\sqrt w\) 再扣权导数。多出的 \(C_A\int w z^2\mathscr G(Da)\) 由 ZR33 第一式控制，即得 \(\mathscr G(Ha)\) 项。全页不要求 \(\int\mathscr G(a)=O(1)\)，也没有以 \(\beta\) 逐边粗界替掉 ZR34。
