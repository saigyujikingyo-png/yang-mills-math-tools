# 对称电核的光滑先验反例，保留 \(O(a)\) 谱窗

考虑两端同先验的单位四元数电核
\[
  \mu(dX,dY)=\mathcal Z^{-1}\Pi(X)
       \exp\!\left[-\beta\sum_{i=1}^2(1-X_i\cdot Y_i)\right]
            \Pi(Y)\,dX\,dY,\qquad X,Y\in (SU(2))^2 ,
\]
基准为概率 Haar，\(\pi\) 为相同的单端边缘，\(P=P_\Pi\) 为条件算子 \(Pf(X)=E[f(Y)\mid X]\)。在 \(L^2(\pi)\) 中 \(P\) 自伴、非负且压缩。非负性由 \(e^{\beta X\cdot Y}\) 的张量幂展开逐项得到。常数为唯一的特征值一方向，因为密度处处严格正。记
\[
 \mathcal E(f)=\langle f,(1-P)f\rangle
      =\tfrac12 E_\mu |f(X)-f(Y)|^2,\qquad
 D(f)=\langle f,(1-P^2)f\rangle,\qquad
 Q(f)=\beta^{-1}\int|\nabla Pf|^2d\pi .
\]
有 \(\mathcal E\le D\le2\mathcal E\)。梯度取两球的全部内禀分量。

**结论。** 沿 \(\beta/\log(1/a)\to11/(3\pi^2)\)，存在同一三角阵上的严格正光滑先验 \(\Pi\)，\(-\beta^{-1}\log\Pi\) 的任意固定阶导数一致有界。给定任意固定 \(g>0\)，可以选择该先验使得

* 一个固定的有界实源 \(s\) 满足 \(Es=0,\ \|s\|_2=1,\ D(s)\asymp a,\ Q(s)\gtrsim\beta a\)。
* 将同一个 \(s\) 截到 \(P\) 的 \(e^{-ga}\le p<1\) 谱窗，记 \(u=\mathbf1_{[e^{-ga},1)}(P)s\)。则 \(\|u\|_2\) 有共同正下端，\(D(u)\lesssim a,\ Q(u)\gtrsim\beta a\)。
* 不截断时也可在此模型上把源沿 \(P\) 真的走 \(\lfloor d/a\rfloor\) 步，\(d>0\) 固定。所得有界读数 \(u_d=P^{\lfloor d/a\rfloor}s\) 满足 \(\|u_d\|_2\gtrsim1,\ D(u_d)\le D(s),\ Q(u_d)\gtrsim_d\beta a\)。

因此 \(Q(f)\le C D(f)\) 在这一对称核类中不成立，严格低频过滤或固定物理距离的真预测均不足以恢复常数。该例仍是**指定先验**，没有把 \(\Pi\) 识别成无外钉各向同性四维 Wilson 原热圆的真实半弧。这里的谱窗是条件算子 \(P\) 的物理步长谱窗，不是量子哈密顿量窗口。

## 1　两条平行边的势与几何下端

记 \(x_i=\operatorname{Re}X_i,\ x=(x_1+x_2)/2\)，\(Y\) 类似。取
\[
     \Pi(X)=e^{-\beta V_\lambda(X)},\qquad
     V_\lambda(X)=\lambda\sum_{i=1}^2(1-x_i^2)+2(1-X_1\cdot X_2),
           \qquad 2/3\le\lambda\le3/4 .
\]
内外两臂用完全同一份 \(\lambda\)。令 \(s(X)=\mathrm{sgn}\,x\)，零集可任意定义。两端同时取负保持概率。写总作用为 \(\Phi\)。用
\(U=(X_1+X_2)/2,\ A=(X_1-X_2)/2,\ W=(Y_1+Y_2)/2,\ B=(Y_1-Y_2)/2\)，则
\(|U|^2+|A|^2=1,\ U\cdot A=0\)，另一边同理。故
\[
 \begin{split}
   \Phi
    &=2[\lambda(1-x^2)+\lambda(1-y^2)+1-U\cdot W]\\
    &\quad+2[2|A|^2+2|B|^2
                 -\lambda(\operatorname{Re}A)^2-\lambda(\operatorname{Re}B)^2
                 -A\cdot B]\\
    &\ge2\phi_\lambda(x,y)
            +2(3/2-\lambda)(|A|^2+|B|^2),                         \tag{1}\\
   \phi_\lambda(x,y)
    &=\lambda(1-x^2)+\lambda(1-y^2)+1-xy
                     -\sqrt{1-x^2}\sqrt{1-y^2}.
 \end{split}
\]
在 \(\operatorname{Im}U,\operatorname{Im}W\ne0\) 处还可在 (1) 的末行上端以外保留
\(|\operatorname{Im}U||\operatorname{Im}W|\,|n_U-n_W|^2\) 这一正项，
\(n_U,n_W\) 为虚部方向。等号极小情形要求两边各自重合，且虚部方向一致。

全局极小恰为全部四条边同为 \(+1\) 或同为 \(-1\)，都是孤立非退化点。事实上臂势本身在这两点的切向二次项已正定。因此维数十二的全积分满足
\[
                            \mathcal Z\asymp\beta^{-6}.              \tag{2}
\]
以下涉及 \(\asymp\) 的常数可在给定的整个 \(\lambda\) 区间一致选取。

## 2　异号事件及门槛

令 \(x\ge0,\ y=-z\le0\)。在 \(0<x,z<1\) 处，
\[
 (\partial_x+\partial_z)\phi_\lambda(x,-z)
 =(1-2\lambda)(x+z)+x\frac{\sqrt{1-z^2}}{\sqrt{1-x^2}}
                          +z\frac{\sqrt{1-x^2}}{\sqrt{1-z^2}}
               \ge (2-2\lambda)(x+z)>0 .
\]
若 \(x\ge z\)，后两项减 \(x+z\) 为
\((A_0-1)(x-z/A_0)\ge0\)，其中 \(A_0=\sqrt{1-z^2}/\sqrt{1-x^2}\)。另一排序同理。沿保持差的线段移到有一坐标为零的边界可下降，端点用连续性处理。在 \(x=0\) 处，唯一最小的 \(z\) 及最小值为
\[
             r_\lambda=\sqrt{1-(2\lambda)^{-2}},\qquad
             b_\lambda=\lambda+1-\frac1{4\lambda} .
\]
沿该边的二阶导数为 \(r_\lambda^2/(1-r_\lambda^2)^{3/2}>0\)，向内的法向导数为 \(r_\lambda>0\)。因此异号域的极小集由两种次序、两种符号及一个公共虚方向 \(n\in S^2\) 构成，最小总作用为 \(2b_\lambda\)。

给出体积因子的验证。在任一极小集的小管中，取 \(x,z\)、\(n_U,n_W\) 和两条三维差向量为坐标。具体将 \(\widehat U=U/|U|\) 的垂直空间取正交局部标架，用其三坐标表示 \(A\)，再由 \(U=\sqrt{1-|A|^2}\widehat U\) 和 \(x=\operatorname{Re}U\) 恢复 \(\widehat U\) 的实部。另一端相同。极小集远离虚部退化处，各图的体积密度有正上下端。由 (1) 和虚部方向差正项，在 \(x=0,z=r_\lambda\) 的邻域
\[
   \Phi-2b_\lambda
       \asymp x+(z-r_\lambda)^2+|A|^2+|B|^2+|n_U-n_W|^2              \tag{3}
\]
对 \(x\ge0\) 成立。上端由 Taylor 或 (1) 以前的等式直接得出。一个线性坐标、九个二次坐标和两个沿极小集的坐标给
\[
   F_\beta:=\mu(xy<0)\asymp
      \frac{\beta^{-11/2}e^{-2\beta b_\lambda}}{\mathcal Z}
       \asymp \sqrt\beta\,e^{-2\beta b_\lambda},
       \qquad \mathcal E(s)=2F_\beta .                            \tag{4}
\]
远离上述管的贡献指数小，由紧性且 \(\lambda\) 在给出的紧区间内。一并有 \(2F_\beta\le D(s)\le4F_\beta\)。

令 \(A_0>0\) 是可自由指定的常数，按
\[
           2\beta b_{\lambda_\beta}=\log(1/a)+\tfrac12\log\beta+A_0 \tag{5}
\]
选唯一 \(\lambda_\beta\)。因为 \(b_\lambda\) 严格递增，\(3\pi^2/22\) 严格落在
\((b_{2/3},b_{3/4})\)，故对充分细的格该选择成立。于是 \(F_\beta\asymp e^{-A_0}a\)。给定 \(g>0\)，先取 \(A_0\) 固定且充分大，使 \(\mathcal E(s)/(1-e^{-ga})\le1/8\)。由谱定理，对上述 \(u\)
\[
  \|u-s\|_2^2\le1/8,\quad \langle s,u\rangle=\|u\|_2^2\ge7/8,\quad
                   \mathcal E(u)\le \mathcal E(s).                  \tag{6}
\]
因 \(s\) 奇且 \(P\) 与同时取负对易，零能常数不参与。对 \(u_d\) 有
\[
 \langle s,u_d\rangle\ge (1-\mathcal E(s))^{\lfloor d/a\rfloor}
                  \ge c_d>0,\qquad \mathcal E(u_d)\le \mathcal E(s)
\]
由谱概率上的凸性。该式用的是同一可逆链的真实条件预测。

## 3　任何保留符号读数的低能向量都支付梯度

以下令 \(h\) 为任一实奇函数，
\[
       \|h\|_{L^2(\pi)}\le1,\qquad
       \langle s,h\rangle\ge c_0>0,\qquad
       \mathcal E(h)\le C_0 F_\beta .                              \tag{7}
\]
证明 \(Q(h)\ge c_1\beta F_\beta\)。这个表述包括 \(s,u,u_d\)，并且无需对谱投影后的 \(u\) 作逐点截断。

**通道中间的小管。** 令
\[
                 \mathcal B_\beta=\{X:|x|\le1/\beta,\ |A|\le1/\sqrt\beta\}.
\]
在 \(X\in\mathcal B_\beta\) 时，条件 \(Y\) 的两个极小管分别靠近
\[
               Y_1=Y_2=(\pm r_\lambda,(2\lambda)^{-1} n_U).
\]
各取一个固定充分小邻域 \(\mathcal G_\pm(X)\)。结论为
\[
 \begin{split}
   \pi(\mathcal B_\beta)&\asymp F_\beta,\quad
   P(X,\mathcal G_\pm(X))\ge c_2,\quad
   P(X,(\mathcal G_+\cup\mathcal G_-)^c)\le C e^{-c_3\beta},\\
   \sup_Y\frac{dP(X,\cdot)}{dY}(Y)&\le C\beta^3 .                  \tag{8}
 \end{split}
\]
确实在两管内把 (3) 的线性项改成绝对误差 \(C/\beta\)，二次项按 \(Y\) 的六个坐标计。首项的上下端都是 \(2b_\lambda+O(1/\beta)\)。这是因为 \(x\) 的绝对值至多 \(1/\beta\)，\(|A|^2\le1/\beta\)，且 \(|A||B|\) 可由任意小倍的 \(|B|^2\) 和常数倍的 \(|A|^2\) 支付。由 (1) 或原等式可在两管外取严格一致的作用亏损。故每支 \(Y\) 积分均为 \(\asymp\beta^{-3}e^{-2\beta b_\lambda}\)，\(X\) 管的 Haar 体积为 \(\asymp\beta^{-5/2}\)，得 (8)。

**低能强迫两支值分离。** 取 \(Y=(1,1)\) 的固定小邻域 \(K_+\)，以及负号邻域 \(K_-\)。缩小上面的固定管，可取 \(\delta>0\) 使
\[
       \Phi(Y,Z)\le 2b_\lambda-\delta
       \quad\text{当 }Z\in K_+,\quad
            Y\in K_+\ \text{或 }Y\in\bigcup_{X\in\mathcal B_\beta}
                                               \mathcal G_+(X).
\]
因为在 \(y=r_\lambda,\ Z=(1,1)\) 的理想位置，总作用为
\(2[1/(4\lambda)+1-r_\lambda]<2b_\lambda\)，且余量在所选区间上一致。负号同理。令 \(m\) 为 \(h\) 在 \(K_+\) 的 Haar 平均。由 (7)、(4) 和 Jensen，
\[
       \int_{K_+\cup(\cup_X\mathcal G_+(X))}|h(Y)-m|^2dY
                                       \le C e^{-c_4\beta}.
\]
此处用真实联合律作平方差的积分，乘回 \(\mathcal Z e^{\beta(2b_\lambda-\delta)}\) 后指数仍严格衰减。负号区域的常数为 \(-m\)。\(\pi\) 在两个端点邻域以外的概率指数小，同时 \(\sup d\pi/dY\le \mathcal Z^{-1}=O(\beta^6)\)。故 (7) 给
\(m=\langle s,h\rangle+o(1)\)，从而 \(m\) 一致有界且有正下端。由 (8)，在每个 \(X\in\mathcal B_\beta\) 上，\(h(Y)-m s(Y)\) 在两个条件管中的条件平方积分一致指数小。

还要处理其余 \(Y\)。按 \(\pi\) 条件于 \(\mathcal B_\beta\) 的平均记 \(E_{\mathcal B}\)。由 (7) 有
\[
          E_{\mathcal B} E[|h(Y)-h(X)|^2\mid X]
                       \le 2\mathcal E(h)/\pi(\mathcal B_\beta)\le C .
\]
在每个 \(X\) 上两支管总概率至少 \(1/2\)，其中 \(h(Y)\) 条件二矩一致有界。故先得 \(E_{\mathcal B}|h(X)|^2\le C\)，继而有 \(E_{\mathcal B}E[|h(Y)|^2\mid X]\le C\)。配合 (8) 的坏管概率和 Cauchy，
\[
         E_{\mathcal B} E[|h(Y)-m s(Y)|\mid X]=o(1).                 \tag{9}
\]

**原梯度。** 令 \(e_X\) 为 \((\Pi_{X_1}\mathbf1,\Pi_{X_2}\mathbf1)\) 的单位化，\(\mathbf1\) 是实四元数一。置
\(\zeta=\sum_i(e_X)_i\cdot Y_i\)，故 \(|\zeta|\le\sqrt2\)。在正、负管的理想中心，\(\zeta\) 分别趋于 \(\pm\sqrt2\,r_\lambda\)。即使只取固定足够小的管，结合 (8) 也有
\(\mathrm{Cov}(s(Y),\zeta\mid X)\ge c_5>0\) 在 \(\mathcal B_\beta\) 上一致成立。由 (9) 和 \(m\) 的正下端，
\[
            E_{\mathcal B}\mathrm{Cov}(h(Y),\zeta\mid X)\ge c_6>0 .
\]
内积配对后求微分给
\[
      \langle e_X,\nabla Ph(X)\rangle
                         =\beta\,\mathrm{Cov}(h(Y),\zeta\mid X).
\]
于是 Jensen 及 (8) 得 \(Q(h)\ge c_6^2\beta\,\pi(\mathcal B_\beta)\gtrsim\beta F_\beta\)。证明完成。

## 4　精确上阶及物理源边界

逐点协方差的一般上界为
\[
      \beta^{-1}|\nabla Ph|^2
       \le \beta\,\operatorname{Var}(h(Y)\mid X)
               E\big[\textstyle\sum_i|\Pi_{X_i}Y_i|^2\mid X\big]
       \le 2\beta\,\operatorname{Var}(h(Y)\mid X).
\]
因此在本例的三个方向上都满足 \(D(h)\asymp a,\ Q(h)\asymp\beta a\)。发散阶数在两条链接内已经达到该通用上端。若要求内侧读数光滑，先取固定光滑奇函数，等于正负一于两支管及端点邻域，在 \(|x|\) 很小时作过渡，需另计过渡区在 \(\pi\) 下的质量。更直接可取随截止缩小的平滑过渡 \(|x|\le1/\beta\)，由 (3) 的同一估计有 \(\pi(|x|\le1/\beta)=O(F_\beta)\)，换去符号函数仅改变 (7) 的固定常数。走正步数的 \(u_d\) 本身也已是光滑有界预测。

电核和每端先验都在同一有限概率空间取值。该势含对每条边实部的偏好及同侧两条边的耦合，未核验无外钉四维 Wilson 半弧所需的完整顶点规范对称、空间平移或多层传递约束。因而结论只排除对称电核与低频过滤单独推出无权上端。
