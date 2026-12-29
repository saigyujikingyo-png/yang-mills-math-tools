# 有限格距上的短时热迹及无穷边

采用 [MOVING](MOVING.md) 的原对象、单位和纸面输入。本页给新限序。
格距仍为 \(d_N^{-1}\)，\(t\) 是整数格步。**只要求**
\[
                   t\to\infty,\qquad d_N/t\to\infty .             \tag{U1}
\]
随 \(N\) 同时选 \(t\)，无须先固定其物理长度。横格可任意大，先后限序见下。
这比只对固定物理形状取完细化后再缩盒多控制了一批真实裸格。
对低温不作数值外推。

## 1　公式和结论

设 \(\chi=\mathbf1_{D=3}\)，
\[
\begin{split}
 L_0(t)&=\tfrac D2\log b(t)+\chi \log(1+\log b(t))+\Lambda_G,\\
 f_{\mathbf a}(r)&=\tfrac D2\log V_s-\tfrac{3D}2\log r
     -2D\sum_{j\in\mathbb Z^3\setminus\{0\}}\log(1-e^{-2\pi r|j/\mathbf a|}),\\
 P_\infty^*(\mathbf a)&=\frac D{\pi^2}\sum_{\ell\in\mathbb Z^3\setminus\{0\}}
                                      |\mathbf a\ell|^{-4},\\
 G(r,\mathbf a)&=f_{\mathbf a}(r)+r V_s P_\infty^*(\mathbf a),
       \qquad V_s=\prod_i a_i,\quad V_b=r V_s.
\end{split}
\]
\(b(t)=1+\log^+(d_N/t)\)。常数 \(\Lambda_G\) 取
[第 91 轮 SHAPE (A2)](../../2026-12-13/physical-renorm91/SHAPE.md)
末行的对数常数，含 \(c_G^{D/2}\) 和分支计数。
坐标乘除逐项。\(G\) 同比零次齐次且四轴对称，
见 [RECTANGULAR (E1)](../../2026-12-13/physical-renorm91/RECTANGULAR.md)。
写 \(\mathbf b=(r,\mathbf a)\)，有限时 \(\mathcal P(\mathbf b)=G(\mathbf b)/V_b\)，
若有无穷边则
\[
       \mathcal P(\mathbf b)=\frac D{\pi^2}
       \sum_{\substack{\ell\in\mathbb Z^4\setminus\{0\}\\
                      \ell_i=0\ \text{若}\ b_i=\infty}}
             \Big(\sum_{i:b_i<\infty} b_i^2\ell_i^2\Big)^{-2}.
\]
空和为零，\(1/\infty=0\)。

本页得到以下两条。第一条供 [分块算法](COMPRESSION.md) 使用。
\[
\begin{split}
 &\sup_{4\le t\le d_N} F(t)\le C\log(2+\beta),                           \tag{U2}\\
 &\sup_{\mathbf b\in[1,\infty]^4,\ t b_i\text{ 为整数或无限}}
   \left|t^4 P(t\mathbf b)-L_0(t)/V_b-\mathcal P(\mathbf b)\right|
                   \longrightarrow0\quad\text{沿 (U1)}.                \tag{U3}
\end{split}
\]
\(P\) 减同一裸作用全无限密度，\(F(t)=t^4P(t,t,t,t)\)。
无穷轴在每个有限裸格上先放开。任一固定正下限可替换 1。
对所有有限对齐形状，用同一真空首根，另有
\[
\boxed{\begin{split}
 S(rt;t\mathbf a)&=L_0(t)+f_{\mathbf a}(r)+o(rV_s),\\
 H(rt;t\mathbf a)&=L_0(t)+f_{\mathbf a}(r)-r f'_{\mathbf a}(r)+o(rV_s).
\end{split}}                                                           \tag{U4}
\]
\(H\) 是全部热谱的 Shannon 熵。特别若三条空间周期 \(X_i/t\to\infty\)，
\(W_3=\prod_i X_i/t^3,\ A=D\pi^2/45\)，则
\[
 \boxed{\begin{aligned}
 S(t;\mathbf X)&=L_0(t)+A W_3+o(W_3),\\
 2S(t;\mathbf X)-S(2t;\mathbf X)&=L_0(t)+\tfrac{15}8 A W_3+o(W_3),\\
 H(t;\mathbf X)&=L_0(t)+4A W_3+o(W_3).
 \end{aligned}}                                                       \tag{U5}
\]
所有余项按给定的联合限序，不含 \(a_{\rm lat}^{-3}\) 的裸片余项。
\(L_0(t)\) 可能大于 \(W_3\)，不能从 \(X_i/t\to\infty\) 直接略去。

## 2　用共同体积斜率消除时钟错位

对固定四边有限盒记 \(\mathscr F(\mathbf u)=(\prod u_i)P(\mathbf u)\)，
它在整数网格沿每根轴凸。沿该轴是未归一热谱幂和的对数减线性函数。
逐轴作分段线性插值，得到分别凸的函数。下文只在整数处读结论。

给定 (U1) 的 \(t\) 列和固定大整数 \(M\)。按 (M5) 选一条子列及共同
\(X/t\to M\)，同时命中 \(M/4\le k_i\le4M\) 间的一切整数四元组。
令
\[
      D_0(x)=F(x)-L_0(x)-G(\mathbf1),\qquad
      B_X(\mathbf u)=\mathscr F(\mathbf u)-L_0(X)
                    -\left(\prod_i (u_i/X)\right) D_0(X),
\]
最后乘子明确为 \(\prod_i(u_i/X)\)。
减去的函数关于每一轴都是仿射，故 \(B_X\) 仍分别凸。
在所有上述网点 \(\mathbf u=(X/k_i)_i\)，由 (M5) 得
\[
                       B_X(\mathbf u)=G(\mathbf u/t)+o(1).          \tag{U6}
\]
这是同一 \(D_0(X)\) 同时消去所有体积斜率。
若只把 \(X/(Mt)\to1\) 代进未经处理的压力，
误差可能含 \(L_0(t)\,|X/(Mt)-1|\)，CLOCK 没给出这个积趋零。

以下插值常数独立于固定的充分大 \(M\)。
在坐标 \(\mathbf u/t\) 下，上述格网覆盖 \([1/2,2]^4\)，
相邻间隔 \(O(1/M)\)。各点值由 (U6) 一致有界。
分别凸性给内盒的上界。下界可取靠近 \(1/3\) 的四坐标网点 \(q\)，
每轴左端再取靠近 \(1/4\) 的网点，右端为待估点，
用逐轴凸性上估 \(B_X(q)\)。待估点作为右上角的权有共同正下界，
其余角点已有上界。故 \([1/2,2]^4\) 有一致双侧界。
相邻弦线遂给较小内盒的一致逐轴 Lipschitz 常数。
比较任一点与格网最近点，因 \(G\) 在此光滑，有
\[
  \left|D_0(t)-(t/X)^4D_0(X)\right|\le C/M+o(1).                   \tag{U7}
\]
在任意固定正紧形状上，加宽所取 \(k_i/M\) 的固定范围即可用同一论证。

假设 \(|D_0(t)|\ge\epsilon_0>0\) 沿某坏列成立。在同格选
\(t\le v\le d_N\) 使 \((t/v)|D_0(v)|\) 最大。则 \(v\to\infty\)，
也有 \(d_N/v\to\infty\)。否则 (M3) 给 \(|D_0(v)|\) 有界而 \(t/v\to0\)。
对 \(v\) 用 (U7) 的子列构造，\(X/v\to M\)，最后 \(v<X<d_N\)，所以
\[
   \big[1-(v/X)^3\big]|D_0(v)|\le C/M+o(1).
\]
先选 \(M\) 大到右侧极限严格小于 \((1-M^{-3})\epsilon_0\) 即矛盾。
故 \(D_0(t)\to0\)。再对任意正紧形状用 (U6) 的插值并令 \(M\to\infty\)，得
\[
          \mathscr F(t\mathbf b)=L_0(t)+G(\mathbf b)+o(1).          \tag{U8}
\]
以上子列法不必反复更换同一次比较的参考盒。

(U2) 随即得到。若该比值无界，取见证列。
有界 \(t\) 由原边单位小球下端给出。有界 \(d_N/t\) 由 (M3) 给出。
两者均趋于无穷时用 (U8) 且 \(b(t)\le1+\log d_N=O(2+\beta)\) 矛盾。

## 3　识别真实无限时间端

对有限且在正紧集内的 \(\mathbf a\) 先证
\[
                  t^4 P(\infty,t\mathbf a)=P_\infty^*(\mathbf a)+o(1).
                                                                     \tag{U9}
\]
在 (U6) 的任一配中网点 \(\mathbf u=X\mathbf v\)，所用
\(\mathbf u/t\) 的每个分量均有正极限。用 (M1)、(U8) 和 (M5) 第二式，
得到 \(t^4 P(\infty,\mathbf u_{\rm sp})\le P_\infty^*(\mathbf u_{\rm sp}/t)+o(1)\)。
对所考察横形状每轴从**较短**的网点夹逼，费用 \(O(1/M)\) 由连续性给出。
取子列反证，最后令 \(M\) 增大，得上端。

下端不需测量。保持 \(t\mathbf a\) 不变，用 \(S(Rt)\le S(t)\)，
对固定整数 \(R>1\) 将 (M1) 的两式相减并代 (U8)，得
\[
      P_\infty^*(\mathbf a)-t^4 P(\infty,t\mathbf a)
             \le\frac{f_{\mathbf a}(1)-f_{\mathbf a}(R)}{(R-1)V_s}+o(1).
\]
分子 \(O(1+\log R)\)，最后才令 \(R\to\infty\)。
这一步和 (M5) 的上端共同识别真空，不先在短盒主项中取最低根。

## 4　放开任意多根轴

此处只用有限格上的轴单调和谱凸性。
不把 [第 85 轮 PRESSURE (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)
直接用在尚未取极限的移动格上。按倒长度坐标取任意趋向给定形状的列。
在极限中趋无穷的坐标个数上归纳，零个由 (U8) 给出。
先假设其余三轴 \(\mathbf a_j\) 每次都有限，允许一些也发散。取一根发散轴作时间，
写 \(t=t_j,\ V_j=\prod_i a_{i,j}\) 和
\[
 U_j(w)=
   w t^4P(wt,t\mathbf a_j)-L_0(t)/V_j
   =\frac{S(wt;t\mathbf a_j)-L_0(t)}{V_j}
                                +w\, t^4P(\infty,t\mathbf a_j).
\]
固定整数 \(w\ge2\)，\(U_j(w)\to U(w)=w\mathcal P(w,\mathbf a)\) 由归纳假设，
\(\mathbf a\) 是其余轴的极限。由显式式子
\(U(w)/w\to\mathcal P(\infty,\mathbf a)\)。
其余轴都有限时用 \(f_{\mathbf a}(w)=O(1+\log w)\)，
有无穷轴时用至多三维的可和级数作支配。

先有
\[
 \limsup_j t^4P(\infty,t\mathbf a_j)\le\mathcal P(\infty,\mathbf a).
\]
确实把其余发散轴先缩到固定的 \(M t\)，用 (U9)，再令 \(M\to\infty\)。
反向由 \(S\) 的时间单调，对每个固定偶数 \(w\) 有
\[
    t^4P(\infty,t\mathbf a_j)\ge [U_j(w)-U_j(w/2)]/(w/2).
\]
先取格列极限再令 \(w\to\infty\) 即得相反界。
若本次时间 \(r_j\to\infty\) 但仍有限，凸性与单调性给
\[
  U_j(w)+(r_j-w)\frac{U_j(w)-U_j(w/2)}{w/2}
       \le U_j(r_j)
       \le U_j(w)+(r_j-w)t^4 P(\infty,t\mathbf a_j).
\]
除以 \(r_j\) 取同一次序极限，完成归纳。若原有无穷轴，
可在每个固定格上先以足够长的有限轴把 \(t^4P\) 误差、
\(L_0(t)/V_b\) 和倒长度误差均压至 \(1/j\)，然后用刚证结果。
这证明对每一列都收敛到极限形状的值。也给 \(\mathcal P\) 在该紧化上的连续性，
或用 [第 91 轮 UNIFORM 第 2 节](../../2026-12-13/physical-renorm91/UNIFORM.md)
已有的同一显式函数连续性。紧性遂给 (U3)。

## 5　时间导数与纯度

(U3) 减 (U9) 的一般形状版本并用 (M1)，得 (U4) 的第一式。
对第二式，以 \(z\in[1/2,2]\) 为变量，
比较 \(S(zrt;t\mathbf a)/(rV_s)\) 与
\((L_0(t)+f_{\mathbf a}(zr))/(rV_s)\)。
后者的二阶导在全部 \(r,a_i\ge1\) 上一致有界。确实
\(f_{\mathbf a}''(u)\le C u^{-2}\prod_i(1+a_i/u)\)，
逐坐标的几何级数即得，代 \(u=zr\) 乘 \(r/V_s\) 有界。
前者凸，取 \(z=1\) 两侧的固定差商，端点取最近格步，
误差在格列极限后只剩常数乘步长。再让步长趋零。
由 \(H=S-u\partial_u S\) 得第二式。这里正谱定义实时间幂，
差商只用实际整数步。固定正紧的时间倍率也可向最近格步取整。

三条横倍率均发散时，(U3) 中时间倍率 \(w\) 固定，
\(\mathcal P(w,\infty,\infty,\infty)=A/w^4\)，
\(\mathcal P(\infty,\infty,\infty,\infty)=0\)。
故 \(S(wt)=L_0(t)+ A W_3 w^{-3}+o(W_3)\)。
代 \(w=1,2\) 和上述差商即为 (U5)。

这给 [第 98 轮 TRACE](../../2026-12-13/physical-flow98/TRACE.md)
确定性一段选列在 \(t\asymp(n/\log\log n)^{1/4}\) 上的对数费用
\(O(n^{9/4}(\log\log n)^{3/4})\)，\(\varepsilon=n^{-p}\)。
[分块算法](COMPRESSION.md) 把这里的幂次从 9/4 降到 2。
本页所有首项处于物理短时端。对真实冷的形状不承诺同样的
\(f_{\mathbf a}\)、真空误差或质量间隙。
