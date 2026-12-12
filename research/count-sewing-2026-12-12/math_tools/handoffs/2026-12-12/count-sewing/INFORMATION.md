# 给定两片后的标签费可直接读成正项

独立核对 [三圆漂移](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/8967893435dcc6d33f8c2ef8308bee9376305269/research/three-ring-drift-2026-12-12) 的 DRIFT、LABEL 和 PREFIX。这里的四片条件信息属于局部读数的**整片上界**，不用于 [ANTIPODE](ANTIPODE.md) 的方向位。自然对数，所有时长对齐同一裸格。

## 1　换位和给定的先后

令 \(\pi\) 是原 \(R\) 圆单片律，\(p_s=K_sK_{R-s}/Z_R\)，\(r_s=K_s^2/Z(2s)\)，核均按点相乘。置
\[
 h_s=E_{p_s}\log(K_s/\sqrt{\pi\pi'}),\quad
 g_s=h_s-h_{R-s},\quad I_s=h_s+h_{R-s}-F(R),\quad
 e(s)=h_s-h_{s+\ell},\quad B(s)=I_s-I_{s+\ell}.
\]
\(I_s\) 为两张完整空间片的互信息。给 \(X_{-\ell},X_v\) 后，弧内 \(X_0=x,X_b=y\) 的条件独立密度与真联合密度之比的倒数是
\[
 \frac{K_b(x,y)K_{v+\ell}(X_{-\ell},X_v)}
      {K_{b+\ell}(X_{-\ell},y)K_v(x,X_v)} .
\]
因此 \(C(b,v)=I(X_0;X_b\mid X_{-\ell},X_v)=e(b)-e(v)\ge0\)，适用于 \(0<b<v<R-\ell\)。

原三片 \(K_s K_\ell K_{R-s-\ell}/Z_R\) 与延长后反向三片 \(K_{R-s}K_\ell K_{s+\ell}/Z(R+2\ell)\) 的相对熵为
\[
 D_\ell(s)=g_s-g_{s+\ell}+F(R+2\ell)-F(R).
\]
不可把第二个归一改为 \(Z_R\)。使用
\(g_b=F(2b)-F(R)-D(p_b\Vert r_b)\) 及对称的另一端，
\[
   0\le D_\ell(s)\le J_R(2s),\qquad
   J_R(t)=F(t)+F(2R-t)-2F(R),\quad 2s+2\ell\le R.                  \tag{25}
\]
最后的凸性比较是 \([R,R+2\ell]\) 的割线不陡于 \([2R-2s-2\ell,2R-2s]\)。按 \(\ell\) 走过 \(b\) 到 \(R-b\)，若 \(\ell\mid R-2b,\ 2\ell\le R-2b\)，则
\(\sum D_\ell\le2J_R(2b)-2D(p_b\Vert r_b)\)。这是整数格的精确版本。返回同一圆的**未延长**换位时，额外要用略短的 \(J_R(t_0)\) 有界及固定物理余宽。居中 \(F'(R)\) 后，两侧热迹控制长核及前三阶导的 Hilbert–Schmidt 范数。格点非负控制两次延长的平方根差。每步积分必须先并掉中央短核，不能单独界其居中算子范数。沿上游 DRIFT (4) 的条件，累计平方根误差为 \(O_R(\sqrt a)\)，仅限先固定 \(R\)。

## 2　直接读取六组非负项

对 \(0<s<u,\ u+\ell\le R/2\) 令 \(W=B(s)-B(u)\)。因为 \(B(s)=e(s)-e(R-s-\ell)\)，
\[
 \boxed{\quad W=C(s,u)+C(R-u-\ell,R-s-\ell).\quad}                 \tag{26}
\]
两项各自的所有条件与被观测片都在同一 \(R\) 圆。定义 \(C_+=C(s,u), C_-=C(R-u-\ell,R-s-\ell)\)。由
\(D_\ell(s)=e(s)+e(R-s-\ell)+F(R+2\ell)-F(R)\)
可得 \(C_+-C_-=D_\ell(s)-D_\ell(u)\)。故 \(|C_+-C_-|\le J=J_R(2s)\)，特别有
\[
   J+C_+\ \le J+W\ \le 2(J+C_+).                                    \tag{27}
\]
用单个方向 \(C_+\) 即可作同阶上界判据。\(W\) 若要数值原值仍需两个方向。[上游 LABEL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8967893435dcc6d33f8c2ef8308bee9376305269/research/three-ring-drift-2026-12-12/math_tools/handoffs/2026-12-12/three-ring-drift/LABEL.md) 的近端链在共同远片下取分隔片，条件数据处理只允许在该正弧内生成标签；远端的链要反向。单位区间平均用于比较各步 \(B\) 的斜率，不能把近端和远端两个上界相减。

对每个 \(C(b,v)\)，先在原圆上读外片 \(X_{-\ell},X_v\)。在真律下读取 \(X_0\) 及 \(X_b\) 的前缀 \(\mathcal P\)。当前边只需
\[
 E\,D\big(P(\text{边}\mid X_{-\ell},X_v,X_0,\mathcal P)
                \Vert P(\text{边}\mid X_{-\ell},X_v,\mathcal P)\big).
                                                                    \tag{28}
\]
条件相对熵链式法则使逐边和为 \(C\)。比较的第二个混合必须重新对 \(X_0\) 条件积分。对 \(J=D(p_s\Vert r_s)+D(p_s\Vert r_{R-s})\) 各读两片。两棵树的联合律为独立 Haar，(28) 中新片的树即使给其他片也同样成立，由逐站规范变换及各片独立的时间键换元可知。读完树后必须保留树值或用同一规范固定它。三空间方向边长为 \(L\) 的立方盒有 \(m=2L^3+1\) 根非树边，因而至多 \(6m\) 个非负条件相对熵可精确计算 \(J+W\)，或用 \(5m\) 个和 (27)。这是条件积分的项数，未估计取得这些真条件律的样本代价。

## 3　前缀多项式的方向

上游 PREFIX (20)–(22) 可逐项用于 (28)。单链接给足其余场后是 \(|b|\le6\beta\) 的线性指数核，按旧前缀混合后仍有同一上界。两种前缀混合一般不同。取 \(m_u=up+(1-u)q,\ u=(1+e^{-z})^{-1}\)，则相对熵是
\[
 \int_{\mathbb R} u^{-1} E_{m_u}\!\left[\left(
           \frac{u(1-u)(p-q)}{m_u}\right)^2\right] dz ,
\]
其中期望作用于**平方**。投影到实多项式只给下端。采用完整 Gram 的 Schur 上端及上游截断余项才给上端。复条带 \(|\Im z|\le\pi/2\) 的分母分别给两份和一份 \(\sqrt2\)，取 \(\eta=(1+2B\sqrt d)^{-1}\)、\(B=6\beta\)，混合的角度上界 \(B\sqrt d\sinh\eta<1\)。这些界不依赖比较前缀的发生概率，但所需的外层期望必须按真律。在上游单边误差式里把总容差分为 \(6m\) 份即可。不可以临时替换一套看似相近的后验。

[RED](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8967893435dcc6d33f8c2ef8308bee9376305269/research/three-ring-drift-2026-12-12/math_tools/handoffs/2026-12-12/three-ring-drift/RED.md) 的 \(K_b=I+(e^{b/R}-1)\Pi\) 有 \(J=O(1/d)\)，同时 \(C_\ell\sim c\log d/d\)。取 \(d\) 份张量积后，连给两张外片的完整标签费也不能由 \(J\) 的固定倍数控制。此例的核与维数随格族变化，未实现原 Wilson 作用。对带布局的有界方向位可直接走 [ANTIPODE](ANTIPODE.md) 或 [SHARP](SHARP.md)，这两条计算不收整片标签费。
