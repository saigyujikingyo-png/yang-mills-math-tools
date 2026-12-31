# 原方体半圈两端的条件互信息

沿用 [DROP](../physical-audit84/DROP.md) 的原格片律和 \(h_l,I_s,D_s=I_s-I_{s+1}\)。记 \(L=R/2\)，原时钟的 \(L\) 为整数，充分细时半物理步也对齐。所有分母使用这一只 \(R^4\) 上的真空归一迹 \(Z_R\)。以下结果直接针对同一实际提取，不改裸参数。

**结论。** 若某个支撑相在 \((0,g)\) 有正谱，则每个充分大 \(R\) 和该盒一切充分细格上同时有
\[
 \boxed{\begin{aligned}
    I_s-I_{s+1}&\ge c_g R^3 e^{-2gs} && (3\le s\le L-1,\ s\in\mathbb N),\\
    I_s&\ge c_g R^3 e^{-2gs} && (3\le s\le L,\ s\in\mathbb N).
 \end{aligned}}                                                  \tag{H1}
\]
第一行把 [DROP (A34)](../physical-audit84/DROP.md) 延到离半圈只差一步。半圈处 \(D_L\le0\)，故不能再延。最后一步还可换成下文的**单个条件互信息**，只用半圈桥内两片及桥端两片。

## 1　半圈平移的精确读法

半圈联合密度为 \(p_L(x,y)=K_L(x,y)^2/Z_R\)，记 \(p_L^u(x,y)=p_L(x,\tau_u y)\)。因真实整格核非负且空间平移与转移对易，
\[
 \int\sqrt{p_L p_L^u}
       =\frac{\operatorname{Tr}(\tau_u K_R)}{Z_R}=f(u),\qquad
      1-f(u)=\tfrac12\|\sqrt{p_L}-\sqrt{p_L^u}\|_2^2 .            \tag{H2}
\]
共同的 \(\pi_R\otimes\pi_R\) 在该变化下不变。平方根的三角不等式和 \(\|\sqrt p-\sqrt q\|_2^2\le D(p\Vert q)\) 给
\(1-f(u)\le 2 I_L\)。
取 \(g'<g\) 仍有正窗，用 [SHIFT (W1)](SHIFT.md) 并吸收 \(R^3\) 得 (H1) 在 \(s=L\) 的第二行。这个端点还有只用谱和的短证明，见 §5。

## 2　一条任意短带的正频率

只在最后若干整数步需要额外的窄带输入。对任一正谱窗 \((0,g)\)，可以把 [WINDOW §1–2](../physical-audit84/WINDOW.md) 的实带 \(V\) 做到宽 \(w=1/2\)。具体如下。

由[逐相固定盒词稠密](../../../../scalar/local_word_density.md)，在 \(1/32<t<1/16\) 内选一个严格分离的正时词，其在 \((0,g')\) 有正权，\(g'<g\)。对其先取小的时间差 \((1-\tau_\delta)/2\)，其中 \(0<\delta<1/32\) 属于嵌套时间格。正能上乘子不消失。按满支撑和连续谱测试，混合反射谱 \(\mu\) 在该窗仍有正质量。

有限实线性组合 \(P(E)=\sum_j c_j e^{-t_j E}\)，其中 \(t_j\in(0,1/8)\) 取嵌套时间格点，在实 \(L^2(\mu)\) 稠密。若一个实函数与它们都正交，其与 \(\mu\) 的乘积是有限符号测度，Laplace 变换在右半平面上全纯，在一段实区间上为零。因此全部非负整数矩在 \(z=e^{-E}\) 变量下为零，零次矩由连续性得到，故测度为零。利用此稠密性逼近正窗示性函数，取 \(g'<g_0<g_1<g\)，可保留
\[
                    Q_4>e^{-4g_0} Q_0,\qquad Q_0>0 .
\]
按 WINDOW 的固定分离点代理，先对同一底词取有界代理，再作这有限组实际平移。实部与虚部的自配对可选保留严格余量的一项。共同缩放后，时间差以前的带读数 \(V\) 有 \(|V|\le1\)，两端有固定空段，支架容于宽 \(w=1/2\) 的带。时间差在谱上给 \((1-e^{-\delta\omega})^2/4\)。负频率贡献由 \(C\sup_{v\ge0} v^2e^{-(R-2w-4-2\delta)v}=O(R^{-2})\) 控制，零附近正频率先选固定 \(\epsilon>0\) 截掉。余下如 WINDOW §2 得
\[
 \frac{1}{Z_R}\sum_{\epsilon\le E_j-E_i\le g_1}
               e^{-(R-2w)E_i}|A_{ij}|^2\ge q>0 .                 \tag{H3}
\]
\(A\) 为实际带插入核，已除真空。必要时选择反射带以对齐矩阵元方向。用实正交能量基，把 \(A\) 分成对称部及反对称部。两部仍为幅度至多一的真实读数，因互为时间反射的两读数可取半和或半差。按 \(|A_{ij}|^2\le2(|A^+_{ij}|^2+|A^-_{ij}|^2)\)，每盒每格可取其中一部，缩小 \(q\) 后 (H3) 仍成立。此后 \(A^{\mathsf t}=\eta A,\ \eta=\pm1\)。

## 3　桥端密度消去条件核分母

取 \(0<s<L\)，\(b=(L-s)/2\ge w\)，各长对齐。定义
\[
 {\cal J}(s)=I(X_b:X_{b+s}\mid X_0,X_L)
           =h_s+h_L-2h_{s+b}.                                   \tag{H4}
\]
给定 \(x=X_0,y=X_L\)，第一半圈是长度 \(L\) 的真实桥。令 \(u=X_b,v=X_{b+s}\)。条件联合密度为 \(K_b(x,u)K_s(u,v)K_b(v,y)/K_L(x,y)\)，除以两个条件边缘后只剩
\(K_s(u,v)K_L(x,y)/[K_{s+b}(x,v)K_{s+b}(u,y)]\)，故有 (H4)。把 \(u,v\) 分别扩成左右完整子路径 \([0,b]\)、\([b+s,L]\)，条件互信息不变。给定 \(x,y,u,v\) 后两条路径按各自端点独立补齐，且各自的核只用本侧端点。

令 \(B=K_{b-w} A\)，即在左子路径靠内端读 \(A\)，右侧读其反射 \(B^{\mathsf t}\)。记两读数为 \(U,V'\)，绝对值均至多一。条件协方差的平均为
\[
 \begin{split}
 {\cal C}(s)
  &=E[UV']-E[E(U\mid X_0,X_L)E(V'\mid X_0,X_L)]\\
  &=Z_R^{-1}
    \left\{\operatorname{Tr}(K_L B K_s B^{\mathsf t})
                      -\operatorname{Tr}[(B K_{s+b})^2]\right\}.  \tag{H5}
 \end{split}
\]
第一项直接闭圈。第二项中两个条件期望分子为
\((B K_{s+b})(x,y)\) 和 \((K_{s+b}B^{\mathsf t})(x,y)\)，各自分母 \(K_L(x,y)\)。外端联合密度恰为 \(K_L(x,y)^2/Z_R\)，两个分母同时消去。反射分子是前一分子交换 \(x,y\) 后的值，故出现矩阵平方的迹。

代入实谱并对换 \(i,j\) 平均，得
\[
 \boxed{\quad
 {\cal C}(s)=\frac1{2Z_R}
 \sum_{ij}e^{-s(E_i+E_j)}
  \left|e^{-(2b-w)E_i}A_{ij}
                 -e^{-(2b-w)E_j}A_{ji}\right|^2 .
 \quad}                                                         \tag{H6}
\]
反对称部同样适用。每一正窗项提出第一指数后，额外因子
\((1-\eta e^{-(2b-w)(E_j-E_i)})^2\)
至少为 \((1-e^{-w\epsilon})^2\)。余下指数恰为 \(e^{-(R-2w)E_i-s(E_j-E_i)}\)，故
\[
              {\cal C}(s)\ge c e^{-g_1 s},\qquad
       {\cal J}(s)\ge\tfrac12{\cal C}(s)^2\ge c' e^{-2g_1s}.        \tag{H7}
\]
第二步是在每个桥端条件下用 Pinsker，再按端点平均和 Jensen。信号使用的是真实联合分布与同一对端点下条件独立分布之间的差。

## 4　最后一个整数步

由 \(s+2b=L\) 和 \(h\) 的离散凸性，
\[
 \begin{split}
 (I_s-I_L)-{\cal J}(s)
     &= h_{R-s}+2 h_{s+b}-3h_L\ge0,\\
             {\cal J}(s)&\le I_s-I_L\le (L-s)D_s .
 \end{split}                                                     \tag{H8}
\]
第一行三个自变量的平均恰是 \(L\)。第二行末项只对整数 \(s,L\) 使用。故从 (H7) 得 \(D_s\ge c'e^{-2g_1s}/(L-s)\)。当 \(s\ge R/4\) 时，\(2(g-g_1)s\) 的余量可同时吸收 \(R^3(L-s)\)。其余整数时距用 [DROP (A34)](../physical-audit84/DROP.md)。得到 (H1)。

特别是 \(s=L-1\) 时，只需一次半步的条件互信息
\[
 {\cal J}_R= I(X_{1/2}:X_{L-1/2}\mid X_0,X_L).
\]
有 \({\cal J}_R\le D_{L-1}\)。由 [PREDICT (22)](../physical-cooling85/PREDICT.md) 在大盒上 \(\limsup_N D_{L-1}\le C R\)。若正窗存在，则 \({\cal J}_R\ge c_g R^3 e^{-gR}\)。因此对三种量
\(Y_R={\cal J}_R,\ D_{L-1},\ I_L\)
分别有
\[
              \Delta_\xi\ \ge\
                \limsup_R -R^{-1}\log(\liminf_N Y_R).             \tag{H9}
\]
前两者不受 \(I_s\) 中随 \(s\) 不变的部分影响。没有证明这些量实际指数小。

## 5　半圈总信息的另一条短证明

用 [DROP (A36)](../physical-audit84/DROP.md) 得 \(I_L\ge S(R)\)。也可直接以
\[
 \int\sqrt{p_L(x,y)\pi_R(x)\pi_R(y)}
     =Z_R^{-1/2}\langle\sqrt{\pi_R},K_L\sqrt{\pi_R}\rangle
       \le Z_R^{-1/2}
\]
和相对熵下界 \(-2\log\int\sqrt{pq}\) 得出。对 (H3) 取 \(w=1/2\)。按 [MOMENTUM (M8)](MOMENTUM.md) 的迹 Hölder 步，\(2w\mid R\)，故
\[
       \frac1{Z_R}\sum_{i>1,j}e^{-(R-1)E_i}|A_{ij}|^2
                         \le (1-e^{-S(R)})^{1-1/R}.
\]
若右边至少 \(q/2\)，则 \(S(R)\) 有固定正下端。若更小，(H3) 中必有首编号发出的正窗跃迁，所以 \(S(R)\ge\log(1+e^{-g_1 R})\)。两种情形都给 (H1) 所需的 \(I_L\) 下界。这个证法完全不需空间动量分析。

最后，对一切宽半步的实有界读数 \(|U|\le1\) 取相应插入 \(A\)。在 (H6) 令 \(s=L-1,\ b=w=1/2\)，定义
\[
 {\cal C}_R^*=\sup_A
  \frac{\|K_{(L-1)/2}
       (K_{1/2}A-A^{\mathsf t}K_{1/2})K_{(L-1)/2}\|_{\rm HS}^2}
       {2Z_R}.
\]
插入核始终由真实路径读数产生。由 (H5)–(H7)，
\[
   {\cal C}_R^*\le\sqrt{2{\cal J}_R},\qquad
      \Delta_\xi\ge
          \limsup_R\frac{-2}{R}\log\!\left(\liminf_N{\cal C}_R^*\right).
\]
这里的下界只依赖原半圈两端条件协方差的最大值，完全消去了常值模式。
