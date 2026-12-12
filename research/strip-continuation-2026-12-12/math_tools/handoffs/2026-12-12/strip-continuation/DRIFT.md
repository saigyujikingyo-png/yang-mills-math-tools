# 三片换位只收三圆弯曲

原有限格上，普通空间周期、测量的群与表示、Gauss 投影和裸作用一律固定。记 \(F(t)\) 为**裸**配分函数的对数，\(K_t=T^{t/a}\) 的 \(T\) 已除最大特征值，\(S(t)=\log\operatorname{Tr}K_t\)，\(Z_R=e^{S(R)}\)。两者相差线性函数。除求导外所有时间都取整格，核密度相对积 Haar。所有对数为自然对数。令
\[
 J_R(t)=S(t)+S(2R-t)-2S(R),\qquad m=-S'(R),\qquad
 L(s)=S(s)-S(R)+m(s-R).
\]
取 \(0<t<R\)。凸性给 \(0\le L(s)\le J_R(t)\) 对 \(t\le s\le2R-t\) 成立。以下在每个固定 \(R,t\) 及固定缓冲 \(\epsilon>0\) 上，沿 \(J_R(t)\le B_R<\infty\) 的细格工作。常数允许依赖这些参数。\(S(R)\) 与 \(m\) 均可随细化无界。

## 1　真实相邻步

用[第 60 轮 DRIFT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/innovations60/DRIFT.md) 的朝向，设
\[
 \omega_l=K_l(y,x)T(x,x')K_{R-l-a}(x',y)/Z_R,\quad
 p_l(x,y)=K_l(x,y)K_{R-l}(x,y)/Z_R,
\quad
 g_l=\int p_l\log(K_l/K_{R-l}) .
\]
转置 \(\omega_l^\top\) 只交换 \(x,x'\)。取
\(H_l^2=\int(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2\)，不含二分之一。
设 \(b\ge t/2+\epsilon,\ b\le l<l+a\le R-b\)。则
\[
 \boxed{\quad
 2H_l^2\le \widetilde g_l-\widetilde g_{l+a}
      -2(e^{L(R-a)}-1)+O_R(a^2|\log a|),\quad
 \widetilde g_l=g_l-(R-2l)m .\quad}                                \tag{11}
\]
两个对数相对熵分别为
\[
 D(p_l\Vert K_l^2/e^{S(2l)})=L(2l)-\widetilde g_l,\qquad
 D(p_l\Vert K_{R-l}^2/e^{S(2R-2l)})=L(2R-2l)+\widetilde g_l.          \tag{12}
\]
此处 \(K_l^2\) 是核值逐点平方。故对任一连续子段
\[
  \sum_{i\le l<j}H_l^2\le
   [L(2i)+L(2R-2j)]/2+o_R(1)\le J_R(2b)+o_R(1).                     \tag{13}
\]
与原式相比，\(S(R)/R\) 或 \(m\) 都不单独收费。若用多段，必须按段计，不可把全段的预算重复分配。令 \(u_R(l)\) 为 \(\omega_l,\omega_l^\top\) 的等先验标签后验均值，则
\(\int u_R(l)^2(\omega_l+\omega_l^\top)/2\le H_l^2\)，可接[两端配对](PAIR.md)。

## 2　沿真实格点取微分包络

令
\[
 C_s=e^{m(s-R/2)-S(R)/2}K_s,\qquad B=e^{ma}T .
\]
在 \(2s\in[t,2R-t]\)，\(\|C_s\|_{HS}^2=e^{L(2s)}\)。谱上每次微分只多一个 \(m-E\)，\(E=-a^{-1}\log\lambda(T)\)。在离区间两端至少 \(\epsilon/4\) 的子区间，对 \(j=0,1,2,3\)，用
\(|m-E|^{2j}\le C_\epsilon(\exp(\epsilon(m-E)/4)+\exp(-\epsilon(m-E)/4))\)
控制 Hilbert–Schmidt 范数。若有零特征值，所有正时长上的相应项为零。再用一维 Sobolev 上端或微积分基本定理，得到共同包络 \(W=W(x,y)>0\)，\(\int W^2\le C_R\)，在本页需要的稍宽区间控制 \(C_s\) 及一、二阶导的绝对值。可以在几乎处处的坐标取连续可微版本。这里只要求整数格处正性。

写 \(U=C_l,\ V=C_{R-l-a},\ U'=BU,\ V'=BV\)，撇号在下文只表示前进一步。于是
\[
 \omega_l=U(x,y)B(x,x')V(x',y),\qquad
 p_l=UV',\qquad p_{l+a}=U'V,\qquad
 \int UV=e^{L(R-a)}.
\]
在 \(s=l\) 朝导数相反方向，选择格长为 \(\min(\epsilon/4,\sqrt{U/W})\) 向上取整且至少 \(a\)。由该格点非负和 Taylor 上端，
\[
 |U'-U|\le C_R(a\sqrt{UW}+a^2W).
\]
对 \(V\) 相同。这里允许缩小 \(\epsilon\) 到一以内。这个论证不需要在格点之间有逐点正核。

## 3　剪裁熵及两项线性抵消

取 \(\phi=\operatorname{clip}(\log(U/V),[-2|\log a|,2|\log a|])\)，限制 \(a<1/2\)。对转置的共同坐标 \(y\)，
\[
 (\omega_l-\omega_l^\top)(\phi(x,y)-\phi(x',y))\ge0 .
\]
若两端都未被截断，左端至少为 \(4(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2\)，因为两端之差此时就是对数似然比。在被截的一端 \(\min(U,V)\le a^2 W\)，上节导数估计给 \(UV'+U'V\le C_R a^2 W^2\)。把另一端积掉，由对称性和并集界，截去的平方根差总量为 \(O_R(a^2)\)。因此
\[
            2H_l^2\le\int(p_l-p_{l+a})\phi+O_R(a^2).                \tag{14}
\]
还需查这张式子是否留下整体斜率。对每个 \(x,y\) 先除以 \(W\)，令 \(u=U/W,v=V/W\)，撇号同理，均在 \([0,1]\)。写 \(j(s)=s\log s\)。有
\[
 \begin{split}
 uv'\log(u/v')-u'v\log(u'/v)
   &=v'j(u)-u j(v')-v j(u')+u' j(v)\\
   &=(uv'-u'v)\phi+u(v-v')+v(u-u')+O_R(a^2|\log a|).
 \end{split}                                                       \tag{15}
\]
在 \(u,v\ge a^2\) 时，\(\phi=\log(u/v)\)。用
\(0\le j(u')-j(u)-j'(u)(u'-u)\le (u'-u)^2/u\)
及上节估计即可。若 \(u<a^2\) 或 \(v<a^2\)，相应撇号也至多 \(C_Ra^2\)，用 \(s|\log s|\) 的近零上端直接逐项控制等式。乘回 \(W^2\) 后积分，左端给 \(\widetilde g_l-\widetilde g_{l+a}\)，两项裸线性差各给 \(e^{L(R-a)}-1\)。代入 (14) 得 (11)。只用正整数幂作概率核，有限格没有把三片换成真空的二片联合。

## 4　边界

在 \(l=t/2\) 精确贴边时，本页的导数包络需要向外再留正距，可在检验中改取 \(l\ge t/2+1\)。固定 \(R\) 先细化后，该改动仅在指数常数中付费。三片换位只控制交换后的**边缘**，给定一端的近臂条件互信息还要另证，见 [CIRCLE](CIRCLE.md) 与 [EXAMPLE](EXAMPLE.md)。
