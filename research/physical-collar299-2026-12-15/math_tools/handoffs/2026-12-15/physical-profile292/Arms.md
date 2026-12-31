# 整个时间臂的点态恒等式

继续用[时距页](Profile.md)的同一峰圆、原转移和两支。以下两臂及有限个全片各自按真格边读数，保留时间键。两个不交闭时间臂 \(A,B\) 的长度为 \(a_1,a_2\ge0\)，中间两道空隙为 \(g_1,g_2\ge8a\)，
\(a_1+a_2+g_1+g_2=T\)。零宽臂表示一张片。此页用 \(A,B\) 自身作完整记录。部分记录可以下投影取上端。

## 1　有向间隙项

对圆上的有向弧 \(e=(r,r+t)\)，\(0<t<T\)，记
\[
 b(e)=\log\frac{W_t(z_r,z_{r+t})}
                  {\sqrt{D_T(z_r)D_T(z_{r+t})}},\qquad
 D_t(x)=W_t(x,x).
\]
用 \(e'\) 表示同一对端片之间的反向补弧，长度 \(T-t\)。所有密度相对于实际片底，热核在两端对称。只要两段各长至少 \(8a\)，就有
\[
 \begin{aligned}
 i_\mu(z_r:z_{r+t})&=\log F(T)+b(e)+b(e'),\\
 E_\mu e^{b(e)}&\le F(t)/F(T)\le C,\qquad
 E_\mu e^{-c(T-t)-b(e)}\le1 .
 \end{aligned}                                                       \tag{PI15}
\]
第一项上端由 \(W_t(x,y)\le\sqrt{D_t(x)D_t(y)}\) 及两个相同边缘 \(D_T/F(T)\) 的 Cauchy。第二项先约去两片真密度的一道 \(W_t\)，余下二次型
\(\langle\sqrt{D_T},W_{T-t}\sqrt{D_T}\rangle/F(T)\le e^{c(T-t)}\)。没有以逐点热根外推开弧比值。

定义
\[
 C(e)=
 \begin{cases}
   \ell_{Y(r,t)},& t\le T/2,\\
   0,&t>T/2 .
 \end{cases}
\]
由 PI1–4、PI15，在两支分别有
\[
 \begin{aligned}
 E_{P_+}|b(e)|&=O(1),\\
 E_P |b(e)+c(T-t)-C(e)|&=o(L),\\
 E_P C(e)&=e^{-ct}\mathcal H+o(L).
 \end{aligned}                                                       \tag{PI16}
\]
实际证明如下。非空支上，PI15 给两个正部的 \(O(1)\) 上端，和的绝对均值也由 PI1、\(\log F(T)=L+O(1)\) 控制。空号支令 \(D(e)=b(e)+c(T-t)\)。两项 \(D(e),D(e')\) 负部均值 \(O(1)\)，而
\[
 D(e)+D(e')=i_\mu(z_r:z_{r+t})+cT-\log F(T).
\]
当 \(c\min(t,T-t)\ge16\log T\)，由 PI3–4 两项绝对均值都是 \(O(1+\log m)\)，且 \(E_P C(e)=o(L)\)。否则长弧的 \(D\) 正部均值至多 \(16\log T+O(1)\)。短弧用同一两片的 PI1，代回上式即得。最后一行直接用时距页 §3，远距由 SR6 的短前缀上端。只需单个有向间隙的信息，不需要绕圆各弧独立。

## 2　整臂之间的互信息

以 \(\gamma_1,\gamma_2\) 为两道空隙对应的弧，\(\alpha_1,\alpha_2\) 为两只时间臂各自的补弧。真边缘给出精确等式
\[
 i_\mu(A:B)=\log F(T)+b(\gamma_1)+b(\gamma_2)-b(\alpha_1)-b(\alpha_2).
                                                                    \tag{PI17}
\]
确实分子只多两道空隙核，分母多各臂的补弧核，臂内原场权逐项抵消。四个端点的 \(D_T^{1/2}\) 也抵消。若某臂为一张片，其补弧长 \(T\)，约定 \(b=0,C=0\)，在 PI16 最后一行仅有 \(O(Le^{-cT})\) 误差。若 \(0<a_i<8a\)，其补弧长接近 \(T\)，PI15 仅需 \(F(T-a_i)/F(T)\le C\)，故 \(E_P|b(\alpha_i)+ca_i|=O(1)\) 及 \(E_{P_+}|b(\alpha_i)|=O(1)\) 仍成立。这样臂宽没有正下端要求。

由 PI16–17 及 \(cT-\log F(T)=O(1+\log m)\)，
\[
 \boxed{\begin{aligned}
 E_P|i_\mu(A:B)-C(\gamma_1)-C(\gamma_2)+C(\alpha_1)+C(\alpha_2)|&=o(L),\\
 E_{P_+}|i_\mu(A:B)-L|&=O(1),\\
 I_P(A:B)&=\mathcal H\,\Xi+o(L),\\
 2 I_\mu(A:B)&= L+\mathcal H\,\Xi+o(L),\\
 \Xi&=e^{-cg_1}+e^{-cg_2}-e^{-c(T-a_1)}-e^{-c(T-a_2)} .
 \end{aligned}}                                                       \tag{PI18}
\]
PI4 允许将 \(P,P_+\) 各自真密度用于第一、二行。换回原 \(G\) 时可用臂积支配
\[
 M\le e^{c(a_1+a_2)}F(g_1)F(g_2)/F(T)\le C X^2 .
\]
因此原律信息密度截入 \([0,2L]\) 后换筛选只需 \(2L X^{-1+o(1)}\)，余尾均值 \(O(1)\)。两支密度用 PI4。由于 \(cT\sim L\)，两个负的指数项中至多一项能保持正下端。当两臂都很长、两隙都短时，空号部分可接近 \(2\mathcal H\)，这里不能把 \(\Xi\) 自动截到一。两隙都满足 \(cg_i\ge16\log T\) 时，空号支互信息是 \(O(1+\log m)\)。证明用 PI16 的远距估计对两道间隙的 \(D\) 取上端，两只补弧的 \(D\) 只需负部界。

## 3　任意预定全片网的总相关

给 \(k\ge2\) 张循环排序的全片，弧 \(e_j\) 的长度 \(d_j\ge8a\)。令 \({\rm tc}_\mu\) 表示它们的真联合密度除以各自边缘积的实得对数，\({\rm TC}\) 为其均值。直接约去 \(D_T\) 得
\[
 \begin{aligned}
 {\rm tc}_\mu&=(k-1)\log F(T)+\sum_{j=1}^k b(e_j),\\
 E_P\left|{\rm tc}_\mu-\sum_j C(e_j)\right|&=o(kL),\qquad
 E_{P_+}|{\rm tc}_\mu-(k-1)L|=O(k),\\
 2{\rm TC}_\mu&=(k-1)L+\mathcal H\sum_j e^{-cd_j}+o(kL).
 \end{aligned}                                                       \tag{PI19}
\]
这里只对 \(k\) 项取三角不等式，故 \(k\) 可随层增长到 \(\lfloor T/(8a)\rfloor\)。同一支的总相关密度按 PI4 对 \(k+1\) 个边缘付 \(O(k)\)。若只在每片读四步、六步环，未筛选律的分子最多损失 \(3(k-1)\log2\) 的正对数，见 [CT15–17](../physical-relay290/Center.md) 的同一中心轨道论证。分母对各片独立翻转不变，反向只付真密度比负部。整片信息密度的结论同样转移。公式没有在 \(kL\) 误差中声称保留更小尺度的差分。
