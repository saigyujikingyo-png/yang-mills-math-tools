# 一个增长时距的原 Wilson 交叉下端

以下是从 [RETURN (47)](RETURN.md) 出发的正例。宽度 \(l\) 以格步计，可任意增长到 \(\beta^{1/20}\)，要求各偶周期至少 \(8l^7\)。取第 56 轮单边比较所覆盖的任一固定紧连通矩阵群，内积同 [CURL](CURL.md)。基本 \(SU(2)\) 的单面矩另有直接证明。极限取 \(l\to\infty\) 同时满足这些不等式，不先固定 \(l\) 后自由选择收敛速度。

## 1　归一单位

在空间一片取实的非零紧支光滑 \(\psi\)，关于 \(y\) 偶。令坐标次序为 \(x,y,z\)，\(\widehat\psi(p)=\int e^{-ip\cdot x}\psi(x)\,dx\)，
\[
 \begin{split}
 I&=\int {p_y^2+p_z^2\over2|p|}\,|\widehat\psi(p)|^2{d^3p\over(2\pi)^3},
 & d\mu(p)&=I^{-1}{p_y^2+p_z^2\over2|p|}
                      |\widehat\psi(p)|^2{d^3p\over(2\pi)^3},\\
 \gamma_b&=\int e^{-b|p|}\,d\mu(p),\quad b\ge0,
 & \kappa&=2\int |p|\,d\mu(p)>0 .                                  \tag{54}
 \end{split}
\]
在 \(yz\) 面的中心 \(x_p\) 取 \(w_p=l^{-1}\psi(x_p/l)/\sqrt I\)，其余取向为零。每个时刻**只走本片**的固定根路，置
\[
         A_j=\sum_{p\text{ 在片 }j} w_p B_p\in\mathfrak g,\qquad
         F_j=|A_j|^2,\qquad J=d_{\rm sp}^*w .
\]
这里 \(B_p\) 已含 \(\sqrt\beta\)。\(F_j\) 规范不变，\(A_j\) 只在根处协变。比较多个 \(A_j\) 时先沿根时间线送到同一根，对 \(F_j\) 的读数没有任何影响。

[CURL](CURL.md) 给有限组 \(A_{\lfloor b l\rfloor}\) 的联合中心高斯极限，各色独立且每色的两时距协方差为 \(\gamma_{|b-b'|}\)，二矩收敛。同时 \(l\|J\|_2^2\to\kappa\)。具体核对如下。在整数格的 Fourier 变量上令 \(\widehat p_\alpha=2\sin(p_\alpha/2)\)，\(\cosh E(p)=1+|\widehat p|^2/2\) 只用空间动量。恰当二形式投影在 \(yz\) 分量的符号是
\((\widehat p_y^2+\widehat p_z^2)/(\widehat p_0^2+|\widehat p|^2)\)。
积掉时间频率后的格时 \(k\) 配对恰为
\[
 \int_{[-\pi,\pi]^3}|\widehat w(p)|^2
    (\widehat p_y^2+\widehat p_z^2)
        {e^{-|k|E(p)}\over2\sinh E(p)}{d^3p\over(2\pi)^3}.           \tag{55}
\]
时间积分可用一维二阶差分求逆，指数衰减根为 \(e^{-E}\)，在零格跳跃给分母 \(2\sinh E\)。空间移动再乘相应相位。换元 \(p\mapsto p/l\)，\(l^{-2}|\widehat w(p/l)|\le C_m(1+|p|)^{-m}\) 由逐次有限差分，极限为 \(|\widehat\psi|/\sqrt I\)。故 (55) 的极限和 [CURL (53)](CURL.md) 末尾所用的远距消失均成立。去掉时间因子和分母所得是 \(J\) 的平方，给上面的 \(\kappa\)。

## 2　同一时间表的整块响应

整数 \(k\ge1\) 固定。对 \(p=1,\ldots,k\)，\(\lambda>0\) 固定，取
\[
  U_p=\exp(-\lambda F_{-(p+1)l}/2)-\exp(-\lambda F_{-pl}/2).
\]
每个原词绝对值不超过一，无需裁剪原高斯极限。真端片为 \(\mathcal E=(u,-v)\)，\(0\le u\le A l\)，\(v>(k+1)l\)，\(u+v+kl\) 小于时间周期。\(A\) 为固定实数。源在弧 \((-v,u)\)，第 \(q\) 个试词只用另一弧的连续格步，从 \(u+(q-1)l\) 到 \(u+ql\)，\(q=1,\ldots,k\)。[LIFT](LIFT.md) 构造的实际顺序读数 \(H_q\) 满足
\[
 H_q=F_{u+(q-1)l}-F_{u+ql}+o_{L^2}(1),\qquad
       G=(4g\kappa+o(1)) I_k .                                    \tag{56}
\]
\(G\) 是 (46) 的费用表，区间互不重叠。上式第一个等号在给定原路径后平均辅助量，不把一条噪声路径当成精确试词。

若 \(u/l\to b\)，真实未中心化交叉 \(R_{qp}=E H_q U_p\) 满足
\[
 \begin{split}
 R_{qp}&\longrightarrow
 {g\lambda\over(1+\lambda)^{g/2+1}}
  \big(\gamma_{b+p+q-1}^2-2\gamma_{b+p+q}^2+\gamma_{b+p+q+1}^2\big)
     =:\mathcal R_{qp}(b).                                         \tag{57}
 \end{split}
\]
确实，同一时片平方与另一时片指数的极限配对为
\(g(1+\lambda)^{-g/2}(1-\lambda\gamma_s^2/(1+\lambda))\)。
原平方的一致可积性由联合弱收敛和二矩收敛给出。取两个时间差时常数项精确消失。对任意有界 \(u/l\) 子列抽极限，故收敛到随 \(u/l\) 变化的右端在区间上一致。

令 \(w=e^{-(|p'|+|p''|)}\)，其中 \(p',p''\) 独立取自 \(\mu\)。对任意实 \(c\)，
\[
 c^\top\mathcal R(b)c=
 {g\lambda\over(1+\lambda)^{g/2+1}}
   E\ w^{b+1}(1-w)^2\Big|\sum_{p=1}^k c_p w^{p-1}\Big|^2 .          \tag{58}
\]
对复数用共轭配对。谱变量在 \((0,1)\) 中有无限支撑，故最小特征值在 \([0,A]\) 上以 \(r_*=\lambda_{\min}(\mathcal R(A))>0\) 下控。这里同时覆盖所有方向，不能用逐列正号代替 (58)。

## 3　传给真端点与标签

记 \(\mathcal D=E(\Pi_{\mathcal E}U)(\Pi_{\mathcal E}U)^\top\)。由 (47) 前后的 Gram 比较，
\[
  \mathcal D\succeq R^\top G^\dagger R
       \succeq (r_*^2/(4g\kappa)-o(1)) I_k .
\]
对任意实单位系数用 \(U_c=\sum c_pU_p/\sqrt k\) 作为每个空间位置的有界源。各位置同布局，若移动位置之间的输出重叠 \(b_{\rm out}\) 有界，真实先验标签噪声满足 \(b_{\rm out}/\tau^2\to0\)，则
\[
                 \liminf\nu\ \ge\ {r_*^2\over4g\kappa k}>0 .          \tag{59}
\]
这由 (47) 和 \(D_c\le1\) 得到。可取空间间距大于模板直径与根路包围盒的平移网格，此时 \(b_{\rm out}=1\)。同一空间位置内部的试词取完整系数，(58) 的乘积不能分开取绝对值。若使用不同位置和方向，须按各自完整分母重算。

**范围。** (59) 在原热圆上，无需先取时间真空。\(k,A,\psi,\lambda\) 固定；没有给 \(k\) 或 \(A\) 趋于无穷的共同常数。沿 \(\beta=O(\log(1/a))\)，允许的 \(al\) 趋零。由 (54) 的无隙 Maxwell 极限本身就能产生严格正响应。因此这一进展确认顺序读数能捕获一族切实增长的原信号，也明确排除了据此单独断言物理质量隙。
