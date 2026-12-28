# 中心二阶热差控制所有非零整动量，无需限制两端斜率

本页给出新的单截面条件定理。沿用 [ANGLE 的有限格输入](../physical-affinex103/ANGLE.md) 和同一张整数平移表，需要在每个固定有限平移群上保留**实、逐点非负、自伴正半定**的原转移，平移通过底测度的保测变换作用。只用整步热核、有限群的固定形状谱与角色收敛，以及 [整数标记](../../2026-12-13/physical-shift87/INTEGER.md)。不需要横轴缩放比较。

令 \(K(t)=\sum_i e^{-tw_i}\)，\(M(t)=\sum_{\mathbf m_i\ne0}e^{-tw_i}\)，普通真空归一的 \(w_i\ge0\)。记
\[
 \alpha=\frac1{31}\log\frac{K(1)}{K(32)},\quad
 J=\tfrac12\log[K(1)K(32)]-\log K(33/2),\quad D=2(1-e^{-J}).
\]
有绝对常数 \(C\) 使
\[
 \boxed{\qquad
   \frac{M(1)}{K(1)}\le C D,\qquad
   \sup_{\boldsymbol\theta}
   \frac{K(1)-\Re K_{\boldsymbol\theta}(1)}{K(1)}
           \le 2 C D.
 \qquad}                                                       \tag{T1}
\]
常数不依赖热秩或 \(\alpha\)。[CONSTANT (C2)](CONSTANT.md) 给出一个极大的显式常数，有界斜率时还可取 [PRODUCT (A4)](PRODUCT.md) 的较小上端。特别可用只到时长二的原始绝对二阶差 (T10)。证明先处理三角积分和圆上的水平导数，再核对有限群和原限序。

## 一　由三角积分控制反对称核

本节 \(\|\cdot\|_2\) 是核的 Hilbert–Schmidt 范数，向量核还对其分量平方求和。设 \(R\) 是底概率空间上逐点非负的实对称 Hilbert–Schmidt 核，\(A(x,y)=-A(y,x)\) 是取值于实 Hilbert 空间的平方可积核。幂表示算子复合。则
\[
 \boxed{\quad
 \iint \min(R(x,y)^2,|A(x,y)|^2)\,dx\,dy
 \le 601 \|A\|_2\left(\|AR-A\|_2+\|R^2-R\|_2\right).
 \quad}                                                         \tag{T2}
\]
这里 \(R(x,y)^2\) 是标量平方，而 \(R^2(x,y)\) 是复合核。全程无需 \(R\) 为算子收缩。

先设 \(R>0\)，记 \(R_{ij}=R(x_i,x_j)\)，并写
\[
 d\pi=R_{12}R_{23}R_{31}\,dx_1dx_2dx_3,\qquad
 v_{ij}=A(x_i,x_j)/R_{ij}.
\]
\(\pi\) 的质量为 \(\operatorname{Tr}R^3\le\|R\|_2\|R^2\|_2<\infty\)。三条有向边 \(v_{12},v_{23},v_{31}\) 同分布，且各一阶矩至多为 \(\|A\|_2\|R^2\|_2\)。

取 \(\Phi(v)=\sqrt{1+|v|^2}\)，并记
\[
 {\cal B}(a,b)=\Phi(a)-\Phi(-b)-\nabla\Phi(-b)\cdot(a+b)
 =\Phi(a)-\frac{1-a\cdot b}{\Phi(b)}\ge0 .
\]
对三条有向边的任意一对 \(a,b\)，有
\[
 \int{\cal B}(a,b)\,d\pi
 \le \|A\|_2\left(\|AR-A\|_2+\|R^2-R\|_2\right).                   \tag{T3}
\]
例如取 \(a=v_{23}, b=v_{12}\)。前两项积分相消。记 \(z=\nabla\Phi(b)\)，则 \(|z|\le1,\ R_{12}|z|\le|A(x_1,x_2)|\)。在剩下的 \(z\cdot(v_{23}+v_{12})\) 一项先积掉 \(x_3\)，向量部分成为
\[
 R_{12}(AR)(x_2,x_1)+A(x_1,x_2)R^2(x_1,x_2).
\]
由反对称性消掉主项，第一项用 \(\|Rz\|_2\le\|A\|_2\)，第二项用 \(|z|\le1\)，得到 (T3)。另一相邻边改用 \(RA\)，其误差范数与 \(AR\) 相同，因转置改号。或直接反向重排三点，同时将两条边改号，\({\cal B}\) 不变。

对任意三个向量 \(v_1,v_2,v_3\)，有
\[
 \sum_{i\ne j}{\cal B}(v_i,v_j)\ge
          \tfrac1{100}\min(1,\max_i |v_i|^2).
\]
若三个模均至多一，单位球上 \(\nabla^2\Phi\ge2^{-3/2}I\)，且
\(\sum_{i<j}|v_i+v_j|^2=\sum_i|v_i|^2+|\sum_i v_i|^2\)。
若最大模大于一而最小模至多 \(1/4\)，取该最大最小对，则
\({\cal B}(a,b)\ge\sqrt{1+|a|^2}-1-|a|/4\ge\sqrt2-5/4\)。
余下情形三个向量的模均大于 \(1/4\)，至少有一对夹角余弦不低于 \(-1/2\)，因为三个单位向量之和的模平方非负。该对给
\[
 {\cal B}(a,b)\ge\sqrt{1+|a|^2}-\sqrt{1+|a|^2/4}
                  \ge\sqrt{17}/4-\sqrt{65}/8>1/100 .
\]

将这个不等式用于三条有向边。六次 (T3) 给出 \(\int \min(1,|v_{12}|^2)\,d\pi\) 的上端。积掉 \(x_3\) 后，其权为 \(R(x_1,x_2) R^2(x_1,x_2)\)，换成 \(R(x_1,x_2)^2\) 的误差至多
\(\|A\|_2\|R^2-R\|_2\)，因为 \(R\min(1,|A/R|^2)\le |A|\)。得到 (T2)。若 \(R\) 有零点，则先把核加正常数 \(\epsilon\)，保持 \(A\) 不变，用 Hilbert–Schmidt 复合的连续性及支配收敛送 \(\epsilon\downarrow0\)。这一步避免在零核处错误约掉分母。

## 二　圆上非负函数的水平导数

圆 \(\mathbb T=\mathbb R/(2\pi\mathbb Z)\) 取概率 Haar 测度。令 \(P_t\) 为 Poisson 算子，其乘子为 \(e^{-t|m|}\)。记
\[
         S f(x)=\left(\int_0^\infty t\,|\partial_x P_t f(x)|^2dt\right)^{1/2}.
\]
对任意实非负 \(f\in L^2(\mathbb T)\)，有
\[
                 \boxed{\quad
      \|f-\bar f\|_2^2\le C\int_{\mathbb T} \min(f^2,(S f)^2) .
                 \quad}                                         \tag{T4}
\]
本节范数指圆上的 \(L^2\) 范数，\(\bar f\) 为均值。首先 Parseval 给
\(4\|S f\|_2^2=\|f-\bar f\|_2^2\)。难点是右侧只在 \(f\) 自身有质量的位置测量。

**支撑集估计。** 若实 \(g\in L^2\) 支撑在可测集 \(G\)，则
\[
              \|g-\bar g\|_2^2\le C\int_G (S g)^2.                \tag{T5}
\]
可设 \(|G|>0\)。令 \(u=P_tg,\ v=P_t1_G\)，在正半圆柱上 \(u,v\) 调和且 \(0<v\le1\)。由二阶求导与配方，
\[
 \Delta(u^2 v^{-1/2})
 =v^{-1/2}\!\left[2|\nabla u|^2-2(u/v)\nabla u\cdot\nabla v
             +\tfrac34(u/v)^2|\nabla v|^2\right]
 \ge\tfrac23 v^{-1/2}|\nabla u|^2 .
\]
\(F(t)=\int_{\mathbb T}u^2v^{-1/2}\) 是有界凸函数。确实 \(u^2\le vP_t(g^2)\)，故 \(F(t)\le\|g\|_2^2\)。其无穷端极限为 \(\bar g^2/\sqrt{|G|}\ge\bar g^2\)。积分分部给
\[
 \int_0^\infty\!\!\int_{\mathbb T} t\,v^{-1/2}|\partial_x u|^2
 \le\tfrac32\int_0^\infty t F''(t)\,dt
 \le\tfrac32 \|g-\bar g\|_2^2 .                                  \tag{T6}
\]
例如先在 \([a,b]\) 对 \((t-a)F''\) 积分，因 \(F'(b)\le0\) 得上端 \(F(a)-F(b)\)，再取极限。保留无穷端的减项使右端恰按方差计费。

设 \(I=\int_0^\infty\int_{\mathbb T} t|\partial_x u|^2=\|g-\bar g\|_2^2/4\)。取固定 \(\delta=1/1024\)，由 (T6)，\(v<\delta\) 处的贡献至多 \(6\sqrt\delta\,I<I/4\)。当 \(v(x,t)\ge\delta\)，用实线 Poisson 核 \(1/(\pi(1+X^2))\) 作用在周期提升的 \(1_G(x+tX)\) 上。该式可直接对各 Fourier 模积分得到。取 \(L=4/\delta\)，实线核在 \(|X|>L\) 的质量小于 \(\delta/2\)，所以
\[
 A_{x,t}=\{X\in[-L,L]\colon x+tX\in G\}
\]
的实线长度至少为 \(\pi\delta/2\)。

所需的局部比较如下。令 \(B=(-L-1,L+1)\times(1/2,3/2)\)，给定任意 \(\kappa>0\)，存在 \(C_{\kappa,\delta}\)，使每个实调和函数 \(w\) 和每个上述长度下界的 \(A\subset[-L,L]\) 满足
\[
 |w(0,1)|^2\le \kappa\int_B w^2+
 C_{\kappa,\delta}\int_{A\times(3/4,5/4)}w^2.                     \tag{T7}
\]
若不然，归一 \(\int_B w^2=1\) 后可取中心值平方大于 \(\kappa\)、第二项积分趋零的序列。由调和内估计，在包含内闭矩形的紧集上可提取一致收敛子列。非零极限在直线 \(T=1\) 上实解析，且中心值非零，所以函数
\(\int_{3/4}^{5/4}w(X,T)^2\,dT\) 在 \([-L,L]\) 除零测集外严格正。在所有给定长度下界的集合上，其积分一致有正下界，矛盾。此处只有存在性常数。

施 (T7) 于 \(w(X,T)=\partial_x u(x+tX,tT)\)，以 \(t\,dt\,dx\) 在 \(v\ge\delta\) 部分积分。第一项至多
\(\kappa |(-L-1,L+1)|\int_{1/2}^{3/2}T^{-2}dT\cdot I\)，因为对每个固定 \(X,T\) 先将 \(x\) 平移 \(tX\)，再把 \(t\) 换成 \(tT\)。第二项保留 \(1_G(x+tX)\) 后作同一变换，至多为固定常数乘 \(\int_G(Sg)^2\)。选 \(\kappa\) 使第一项至多为 \(I/4\)，结合低 \(v\) 区即得 (T5)。

现在取 \(G=\{Sf\le f\}\)，置 \(g=f1_G,\ b=f-g\)。若 \(B_f=\int \min(f^2,(Sf)^2)\)，则 \(\|b\|_2^2\le B_f\) 且
\(\int_G(Sg)^2\le2\int_G(Sf)^2+2\|Sb\|_2^2\le(5/2)B_f\)。
将 (T5) 用于 \(g\)，再以均值投影的收缩性处理 \(b\)，即得 (T4)。

## 三　只用固定有限平移群

先处理一个角坐标。固定 \(N\) 和 \(q>2N\)，在实际格上取该方向阶 \(q\) 的平移 \(U_l\)，写 \(U_l f(x)=f(g_lx)\)，\(\theta_l=2\pi l/q\)。用 \(R\) 表示一只固定时长的非负实对称热核，乘任意正标量，和全部 \(U_l\) 交换。取
\[
 c_m=(1-|m|/(N+1))_+,\quad
 F_N(\theta)=\sum_m c_m e^{im\theta}
 =\frac1{N+1}\left|\sum_{k=0}^N e^{ik\theta}\right|^2,\quad
 E_m=q^{-1}\sum_l e^{-im\theta_l}U_l .
\]
有限群 Fourier 投影 \(E_m\) 在 \(-N\le m\le N\) 两两正交。定义逐点非负的实三角多项式
\[
 f_{xy}(\theta)=q^{-1}\sum_l F_N(\theta-\theta_l)R(g_lx,y)
              =\sum_{|m|\le N} c_m e^{im\theta}(E_m R)(x,y).
\]
取值于实 Hilbert 空间 \(L^2((0,\infty),s\,ds)\) 的核
\[
 A_\theta(x,y)(s)=\partial_\theta P_s f_{xy}(\theta)
    =\sum_{|m|\le N} im c_m e^{-s|m|+im\theta}(E_m R)(x,y)
\]
满足 \(|A_\theta(x,y)|=S f_{xy}(\theta)\)。特别地 \(A_0\) 为实反对称核，因为 \(E_m^T=E_{-m}\) 且与 \(R\) 交换。正交性和 \(\int_0^\infty m^2 e^{-2s|m|}s\,ds=1/4\) 对 \(m\ne0\) 给
\[
 \|A_0\|_2\le\tfrac12\|R\|_2,\qquad
 \|A_0 R-A_0\|_2\le\tfrac12\|R^2-R\|_2 .
\]
写 \(b_m=\|E_mR\|_2^2,\ s_N=\sum_{0<|m|\le N}c_m^2b_m\)，则 \(\|A_0\|_2^2=s_N/4\)。由 (T2) 得
\[
 \iint \min(R^2_{\rm pt},|A_0|^2)\le C\sqrt{s_N}\,\|R^2-R\|_2 ,
\]
其中 \(R^2_{\rm pt}\) 表示逐点平方。

将 (T4) 对 \(x,y\) 积分，左侧为 \(s_N\)。对每个 \(\theta\)，用权 \(q^{-1}F_N(\theta-\theta_l)\) 在 \(l\) 上平均，其和为一。令 \(R_l(x,y)=R(g_l x,y)\)，由 \(f_{g_l x,y}(\theta)=f_{xy}(\theta+\theta_l)\) 知 \(A_{\theta_l}(x,y)=A_0(g_lx,y)\)。于是
\[
 \min(f_{xy}^2,|A_\theta|^2)\le3\left[
   \min(R_l^2,|A_{\theta_l}|^2)+|f_{xy}(\theta)-R_l|^2+
                 |A_\theta-A_{\theta_l}|^2\right].
\]
第一项在 \(x,y\) 上的积分刚已控制。后两项按上述权平均，再对 \(x,y,\theta\) 积分，分别为
\[
 \|R\|_2^2-\sum_{|m|\le N} c_m^2 b_m,\qquad
 \frac12\sum_{0<|m|\le N}c_m^2(1-c_m)b_m .
\]
第一式由加权方差恒等式及 Parseval，第二式用投影正交性和
\(\int F_N(\theta)|e^{im\theta}-1|^2\,d\theta=2(1-c_m)\)。
圆积分始终按概率测度。由于 \(c_m^2(1-c_m)\le1-c_m^2\)，得到
\[
 s_N\le C\left[\sqrt{s_N}\|R^2-R\|_2+
                    \|R\|_2^2-\sum_{|m|\le N}c_m^2 b_m\right].     \tag{T8}
\]
这里的插值只构造标量非负函数以应用 (T4)。没有把格上的离散平移延成连续群。

## 四　按原限序取值

事实上可在任意 \(t>0\) 和任意固定 \(c>0\)，取对齐整步的时长 \(t/2\) 普通热核，按同一首值归一并乘 \(c\) 作 \(R\)。对固定 \(N,q\)，由普通迹和有限群扭迹的原两层收敛，
\[
 \|R\|_2^2\to c^2K(t),\qquad
 \|R^2-R\|_2^2\to c^2\sum_i e^{-tw_i}(1-ce^{-tw_i/2})^2,\qquad
 b_m\to c^2\sum_{m_i\equiv m\bmod q}e^{-tw_i} .
\]
先固定 \(N\) 送 \(q\to\infty\)，因每个 \(m_i\) 是真整数且总权可和，余类权趋于精确标记权。最后令 \(N\to\infty\)，(T8) 末两项互相抵消。写 \(s=c^2\sum_{m_i\ne0}e^{-tw_i}\)，得到 \(s\le C\sqrt{s}\lim\|R^2-R\|_2\)。若 \(s>0\) 则除以 \(\sqrt{s}\) 再平方，若 \(s=0\) 直接成立。三轴分别应用后取并，得到
\[
 M(t)\le C\sum_i e^{-tw_i}(1-ce^{-tw_i/2})^2
       =C[K(t)-2cK(3t/2)+c^2K(2t)].                             \tag{T9}
\]
取最小点 \(c=K(3t/2)/K(2t)\)，即有
\[
 \boxed{\quad
 M(t)\le C\left[K(t)-\frac{K(3t/2)^2}{K(2t)}\right].\quad}        \tag{T10}
\]
常数对所有 \(c,t\) 相同。原格上可以先固定目标值 \(c\) 再取限。除去的是首值乘子，仍保留所有零能根。

记 \(J_{a,b}=\frac12(\log K(a)+\log K(b))-\log K((a+b)/2)\)。固定 \(a\)，在 \(b\ge a\) 上 \(J_{a,b}\) 非减，这是 \(\log K\) 的凸性。故 (T10) 的 \(t=1\) 给
\(M(1)/K(1)\le C(1-e^{-2J_{1,2}})\le 2 C(1-e^{-J_{1,32}})\)。扭迹的界由 \(1-\cos\le2\) 直接给出，完成 (T1)。

对于全区间 \(1\le t\le32\)，令 \(\pi_{t,i}=e^{-tw_i}/K(t)\)，则
\[
 \sum_i(\sqrt{\pi_{t,i}}-\sqrt{\pi_{1,i}})^2
   =2(1-e^{-J_{1,t}})\le D.
\]
投影到全部非零标记后用三角不等式，
\[
 \sup_{1\le t\le32}\frac{M(t)}{K(t)}
 \le \left(\sqrt{M(1)/K(1)}+\sqrt D\right)^2
 \le C' D .                                                       \tag{T11}
\]
因此 \(J\to0\) 时，所有这些时间的非零标记热概率和任意平移缝的相对亏量一致趋零。

**去除首根乘子和删除首根的区别。** 若改取 \(K_*(t)=K(t)-1\) 并从二阶差中删掉一份零能，(T10) 一般失效。以概率圆的扩散谱 \(w_m=Lm^2,\ m\in\mathbb Z\) 为例，\(M(t)=K_*(t)\)，当 \(L\to\infty\) 时
\(K_*(t)=2e^{-Lt}(1+O(e^{-3Lt}))\)，故
\(1-K_*(3/2)^2/(K_*(1)K_*(2))\to0\)。它有严格正热核，可用固定有限群对齐的圆近邻随机游走热半群逼近。此检验只涉及单截面。另见 [FAMILY](../physical-affinex103/FAMILY.md) 的抽象整表族，其动量热概率和 \(J\) 同阶，故不能一般地改成 \(o(J)\)。

**尚需的输入。** 这条结论消除了同一空间、上述时段内的 \(d\) 假设。不同空间之间搬移半缝时，[FLAT §2](../physical-affinex103/FLAT.md) 使用的原首指数和实支加性损失仍要单独核算。仅从 (T1) 不能断言绝对 \(M(1)\to0\)，也没有由此单独建立严格初值或真实 Wilson 表的读数。
