# 有物理隙的高信息模型，半衰期内仍可付出发散代价

本例把 [ORBIT-RESPONSE 第 6 节](../bulk-soft59/ORBIT-RESPONSE.md) 的公平标签机制同时放进三个标度。面能 \(\beta s\) 有共同指数矩，单面远条件均值偏差为 \(O(\beta^{-4/3})\)，物理正转移的一个精确低能向量具有 \(I(0)\asymp\beta/b^2\)。对该向量，即使在 [CURVATURE (27)](../grid-innovation/CURVATURE.md) 中同时截到半衰期并减去 \(I/w\)，所得积分仍至少按 \(\beta\) 发散。

物理转移在本例是人为选取的二秩核。空间原律为不相交四圈构成的混合，并无四维各向同性 Wilson 相互作用或原双切口的中介变量构造。因此本例限制的是从真谱窗、反射正和这些标度直接推导 (27) 的办法。对 Wilson 特有的部分仍须另证。

## 1　两组独立的四圈

取 \(a=R/L\)，物理周期参数 \(R>0\) 固定，\(\beta\asymp\log L\)，每个空间位置放两个不共顶点的 \(SU(2)\) 四圈，位置数 \(n=L^3\)。以下估计也适用于 \(n=L^4\) 的抽象位置集。位置间及同位置的两圈均不共边。每圈写 \(x=\operatorname{Re}U_\square\)，其 Haar 密度为 \(2\sqrt{1-x^2}/\pi\)。以
\[
    p_\tau(x)=e^{\tau x}/Z_\tau,\quad
    A=\beta(1-x),\quad d(\tau)=E_\tau x
\]
定义对四条独立 Haar 边的联合密度。整片场记作 \(q\)。条件于一个等概率符号 \(B=\pm1\)，第一组 \(n\) 圈相互独立，参数为
\(\tau_B=2\beta(1+B\beta^{-1/3})\)。第二组取参数 \(2\beta\)，独立于第一组和 \(B\)。整片边缘记作 \(\pi\)，它规范不变，在位置上置换不变。

换元 \(z=\beta(1-x)\) 后，\(A\) 的密度正比于
\[
         {\bf1}_{0<z<2\beta}\sqrt z\,\sqrt{2-z/\beta}\,
                      e^{-(\tau/\beta)z}.
\]
在上述两参数之间，\(A\) 统一有正指数矩，且所有固定阶矩趋向形状 \(3/2\)、速率 2 的 Gamma 律。故 \(EA\to3/4,\ \operatorname{Var}A\to3/8\)，
\[
  d'(\tau)=\operatorname{Var}_\tau x\asymp\beta^{-2},\quad
  d(\tau_+)-d(\tau_-)\asymp\beta^{-4/3},\quad
  E_{\tau_\pm}A=3/4+O(\beta^{-1/3}).
                                                                    \tag{30}
\]
最后一式由密度中平方根的差为 \(O(z/\beta)\)，以及速率改变量 \(O(\beta^{-1/3})\) 得到。在第一组，每圈给定其余所有圈后，条件均值只能在 \(d(\tau_-)\) 与 \(d(\tau_+)\) 之间。相对于真实均值，基本表示特征标的远条件残差逐点为 \(O(\beta^{-4/3})\)。任意面集 \(I\) 还满足 \(E\exp(\sum_{i\in I} A_i/2)\le C^{|I|}\)，先给定 \(B\) 即可。后一项与 [SKELETON (32)](../bulk-next58/SKELETON.md) 的原面集尺度相同。

## 2　第一组在辅助热观测下的真实预测

每条边独立热演化，生成元为单位三球的 \(\Delta/2\)，\(c=3,\ \lambda=e^{-2ct}\)。初始读数 \(s(q)=E[B\mid q]\)，在观测上 \(s_t=E[B\mid Y_t]=E[s\mid Y_t]\)。给定 \(B=\pm1\) 时，每圈的观测密度 \(p_{\pm,t}\) 为 \(p_{\tau_\pm}\) 在圈乘积上的 \(e^{2t\Delta}\) 演化，因为每条边的 Laplace 在乘积函数上均给同一 Laplace。于是
\[
       s_t=\tanh\left(\tfrac12\sum_{i=1}^n
                       \log{p_{+,t}(Y_i)\over p_{-,t}(Y_i)}\right).
\]
写 \(w_s(t)=E s_t^2,\ I_s(t)=E|\nabla s_t|^2\)，\(Y_i\) 表示第一组对应的圈乘积。由 (30)，两种观测的 \(x\) 均值相差至少 \(c_1\lambda\beta^{-4/3}\)。对两平方根的差和和使用 Cauchy，亲和度 \(\gamma_t=\int\sqrt{p_{+,t}p_{-,t}}\) 满足
\(1-\gamma_t\ge c_2\lambda^2\beta^{-8/3}\)。两行联合密度的调和平均不超过几何平均，故
\[
     1-w_s(t)\le\gamma_t^n
              \le\exp[-c_2 n\lambda^2\beta^{-8/3}].                \tag{31}
\]
在有界时间段内，\(\|\nabla\log p_{\pm,t}\|_\infty\le C\beta\)，由初始同一界及热核与左不变导数对易、保持正性得出。利用 \((1-s_t^2)^2\le 1-s_t^2\) 及四边梯度的因子 4，特别有
\[
     \sup_{0\le t\le1}I_s(t)\le C n\beta^2 e^{-c_3 n\beta^{-8/3}} .
                                                                    \tag{32}
\]

为核对上端标度， \(t\ge t_0\) 足够大时每圈观测密度在 \([1/2,2]\) 内，且
\[
        \|p_{+,t}-p_{-,t}\|_{C^1}\le C\lambda\beta^{-4/3}.
\]
确实，对输入群元 \(V\) 作共轭平均后，单圈时间 \(4t\) 的热核减一及其所有所需固定阶导都为 \(O(\lambda)\)。在 \(V=1\) 处，输入一阶导数因共轭不变为零。所以该核和输出一阶导数相对于 \(V=1\) 的差均为 \(O(\lambda(1-\operatorname{Re}V))\)。其 \(p_\tau\) 平均对 \(\tau\) 的导数是与 \(x\) 的协方差，由 (30) 至多 \(C\lambda\beta^{-2}\)。在两参数间积分得上界。于是 \(1-\gamma_t\le C\lambda^2\beta^{-8/3}\)，两乘积密度记作 \(p_\pm^{(n)}\)，使用
\[
   w_s=\frac12\int{(p_+^{(n)}-p_-^{(n)})^2\over
                               p_+^{(n)}+p_-^{(n)}}\le2(1-\gamma_t^n)
\]
和同一梯度公式得到
\[
   w_s(t)\le C n\lambda^2\beta^{-8/3},\qquad
   I_s(t)\le C n\lambda^2\beta^{-8/3}
                        e^{-c_2 n\lambda^2\beta^{-8/3}} .          \tag{33}
\]
第一组的热半衰期因而是 \((\log n-\tfrac83\log\beta)/(4c)+O(1)\)。它同时给 (31) 所用的无量纲参数两侧界。

## 3　第二组的小振幅分量

用第二组的 \(A_i\) 取
\[
    Z_n=n^{-1/2}\sum_i(A_i-E A_i),\qquad
    C(q)=\sin Z_n-E\sin Z_n,\qquad |C|\le2 .
\]
按相同定义写 \(C_t,w_C,I_C\)。由中心极限定理，\(Z_n\) 收敛到 \(Z\sim N(0,3/8)\)，因三阶绝对矩一致有界，直接展开特征函数至二阶即得。于是
\[
   w_C(0)\to (1-e^{-3/4})/2,\qquad
   {I_C(0)\over\beta}\to 8\cdot\tfrac34 E\cos^2 Z >0.                \tag{34}
\]
每圈四边的 \(|\nabla x|^2=4(1-x^2)\)。所以第二式的被积函数为
\(\cos^2 Z_n\,n^{-1}\sum_i(8A_i-4A_i^2/\beta)\)，括号内平均在 \(L^2\) 收敛到 6。

另有 \(w_C(1)\le C_1\beta^{-2}\)。单圈在时刻 1 的共轭平均观测核 \(k(V,y)\) 光滑，且输出密度有固定正下界。同第 2 节，\(|k(V,y)-k(1,y)|\le C(1-\operatorname{Re}V)\)。对任一中心化单圈类函数 \(f\)，
\(|E[f k(V,y)]|\le C\beta^{-1}\|f\|_2\)。
故单圈条件期望在该零均值子空间的算子范数至多 \(C/\beta\)。输入是每个圈分别的类函数，输出的全部边对这些输入的条件期望只读各圈乘积。按每个因子的常数和零均值正交拆分，非空张量项至少有一个这样的收缩因子，不同项像仍正交。因而对整个独立第二组也有同一范数界。

## 4　严格正转移和可达的低窗

固定所需的物理隙 \(g>0\)，取常数 \(0<\theta<g/8\)。定义
\[
    Z_0=w_s(0)+\theta^2a^2 w_C(0),\qquad
    u(q)=\frac{s(q)+\theta a C(q)}{\sqrt{Z_0}},\qquad
    P(q,dq')=\pi(dq')\big[1+e^{-ga}u(q)u(q')\big].
\]
\(u\) 中心且单位范数，\(\|u\|_\infty\le1+2\theta a+o(a)\)，由 (31) 得 \(e^{-ga}\|u\|_\infty^2<1\)。因此 \(P\) 为严格正的可逆转移核，在 \(L^2(\pi)\) 中非零谱为 \(1,e^{-ga}\)。取时间上的平稳双向链，任意站点反射的配对由条件独立性给平方，过相邻步中点的反射配对为 \(\langle f,Pf\rangle\ge0\)，故两种物理时间反射均正。物理单位的正能谱底恰为 \(g\)。

令 \(\bar d=[d(\tau_+)+d(\tau_-)]/2\)，取仅在第一组上的有界光滑源
\(U=\tanh(\sum_i(x_i-\bar d))\) 再中心化。给定 \(B\) 后的和有均值模 \(\asymp n\beta^{-4/3}\)，标准差 \(O(\sqrt n/\beta)\)，故 \(U-B\to0\) 于 \(L^2\)。于是 \(\langle U,u\rangle\to1\)，对任一整数 \(j\ge1\) 有
\(P^j U=e^{-gaj}\langle U,u\rangle u\)。故 \(u\) 确为正物理距离传播后的预测方向，可直接取在包含 \(g\) 的有限能窗内。

取 \(b=\lfloor h/a\rfloor\)，\(h>0\) 固定。由谱及 (32)、(34)，
\[
        D_{\rm phys}=1-\|P^b u\|_2^2=1-e^{-2gab}\asymp1,\qquad
        I_u(0)\asymp\theta^2\beta a^2 .                             \tag{35}
\]
若要求 \(I_u(0)\le4\beta D_{\rm phys}/b^2\)，对给定 \(g,h\) 再取 \(\theta\) 充分小即可。此处只匹配起点梯度及物理损失的标度，未声称实际 Wilson 平滑块能实现这个 \(\pi,P\)。

## 5　半衰期费用的严格下端

对整片附加独立群热噪声。两组的输出独立，故
\[
      w_u(t)=\frac{w_s(t)+\theta^2 a^2 w_C(t)}{Z_0},\qquad
      I_u(t)=\frac{I_s(t)+\theta^2 a^2 I_C(t)}{Z_0}.
\]
输出加权生成元分成两个因子之和，每个因子的生成元像中心。因此对 CURVATURE (24) 的 \(U_u\)，令 \(e_n=\sup_{[0,1]}I_s/(\theta^2a^2)\)，有
\[
       U_u(t)\ge
      \frac{I_C(t)^2}{w_C(t)(I_C(t)+e_n)}
                 \ge\frac{I_C(t)-e_n}{w_C(t)}\qquad(0\le t\le1).
\]
由 (32)，\(e_n\) 小于任意 \(a\) 的固定正幂。由第 3 节，在 \(t_c\le1\) 首次有 \(w_C(t_c)=\beta^{-1}\)。所以
\[
              \int_0^{t_c} U_u(t)\,dt
               \ge\log(\beta w_C(0))-\beta e_n\ge\log\beta-O(1).
\]
另一方面 \(w_u(t)=1+O(a^2)\) 在该段成立，\(w_u(t_*)=1/2\) 的首次时间 \(t_*>1\)，整个半衰期前 \(\int_0^{t_*} I_u/w_u=\log 2\)。由 \((\log I_u)'=H_u-U_u\)，
\[
 \begin{split}
  \frac{\beta}{b^2}\int_0^{t_*}
     \exp\!\left(\int_0^t(H_u-I_u/w_u)\right)dt
    &\ge \frac{c_4\beta^2}{b^2 I_u(0)}
                              \int_{t_c}^{t_*} I_u(t)\,dt\\
    &=\frac{c_4\beta^2}{b^2 I_u(0)}
                     \big(w_u(t_c)-\tfrac12\big)
       \ \ge\ c_5\beta .                                          \tag{36}
 \end{split}
\]
若只用 \(H_u\)，下界仍然成立。由 (31)、(33)，整向量的半衰期与第 2 节的第一组只差 \(O(1)\)。这里的发散来自另一组的极小振幅分量对早期加权生成元的贡献。物理转移在每个格距下只留下同一个正能向量，所以在这个例子里再做任何保留 \(g\) 的物理谱过滤也无法消去该分量。
