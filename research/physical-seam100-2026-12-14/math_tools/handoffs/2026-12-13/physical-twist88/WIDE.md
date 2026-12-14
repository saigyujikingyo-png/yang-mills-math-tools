# 去掉禁用通量能量下界的横向长度上限

本页使用 [FROZEN (46)](../physical-flux88/FROZEN.md)、[TRANSVERSE (57)](../physical-flux88/TRANSVERSE.md) 和 [TENSION (66)](../physical-flux88/TENSION.md)。从固定长宽比的线性指数起步，不需要先证 (61) 的指数宽度低根分配或 (71) 的平方指数。只在同一张已经提取的实形状表上运算。仍须普通表的 [PLATEAU (66)](../physical-scale88/PLATEAU.md)，中心 \(C\) 为有限循环群或 \(\mathbb F_2^2\)。此输入对十月实参尚无证明。以下长度都按一固定单位计。

**结论。** 写 \(a\notin\mathcal U=\bigcup_{L:a_L>0}L\)。存在 \(S,\beta>0\)，使
\[
 \boxed{\qquad
 \min_{u,v} E_{(a,u,v),1}(x,y,z)\ge\beta x
           \qquad(x,y,z\ge S).
 \qquad}                                                        \tag{T136}
\]
能量以普通首级为零，空块取无穷。常数不依赖任何长宽比或横截面积。这里没有以固定短时间的扇区总热迹估计无穷大横截面。证明把试验时长随横截面的最长边加大。整个结论只涉及绕圈标号。

## 1　两根空间周期冻结时的界

用 \(p\) 表示减过共同体积压强的普通压强，
\(B(x,y,z)=xyz\,p(\infty,x,y,z)\)，
\(S_{x,y,z}(t)=\log Z(t,x,y,z)-tB(x,y,z)\)。
各辅助表 \(Z_{L'}\) 都有相同首指数，分别用自己的整数 \(k=k_{L'}\)。对 \(h=k+1\) 取
[外幂 (42)–(53)](../../2026-12-12/physical-cooling85/EXTERIOR.md) 的 \(\delta,D,C_k\)。在 \(\ell\le r\) 且 \(\ell\) 足够大时，置
\[
  M_{\ell,r}(v)=\max_{1\le i\le2D}\delta(v;\ell,r,iv).
\]
存在 \(\gamma>0\)，对全部 \(v=2^j r\)，\(j\ge0\)，有
\[
 C_k M_{\ell,r}(v)\le e^{-\gamma v}.                              \tag{T137}
\]
在 \(v=r\) 这直接来自[固定一根周期 (B2)](../../2026-12-12/physical-thermal85/FROZEN.md)，该处的两个整数指标取 \(1,i\)。同一证明也适用于辅助表，因为 (46) 给出固定紧比例下的指数尾，矩形热谱为正整数重数。此后只沿 \(iv\) 一根轴用外幂 (51) 第一式，另两根一直保持 \(\ell,r\)。时长加倍先用 (47) 把指标缩到 \(1,\ldots,D\)，一次有限扩张给
\(C_kM_{\ell,r}(2v)\le[C_kM_{\ell,r}(v)]^2\)。这里没有在 \(\ell/r\to0\) 时调用紧比例输入。

对普通表还有
\[
 0\le p(\infty,w,\ell,r)-p(\infty,\infty,\ell,r)
          \le \frac{C_* e^{-c_*w}}{w^2\ell r}
                  \qquad(w\ge r\ge\ell\ge S_0).                 \tag{T138}
\]
先取 \(w=v=2^j r\)，令 \(n=\lfloor e^{\gamma v/(4kD)}\rfloor\)。
由外幂 (51) 第二式，
\(\delta(v;\ell,r,nv)\le C(1+n)^D M_{\ell,r}(v)^{1/k}=o(1)\) 一致，故
\(S_{\ell,r,nv}(v)\le\log(2k)\)。
\(S_{\ell,r,2v}(nv)\le S_{\ell,r,2v}(v)\le\log(2k)\) 同样成立。
写 \(V=n v^2\ell r\)，
\(F(t)=\log Z(t,\ell,r,nv)\)。用 \(nv\) 作时间，
\[
 F(v)\ge Vp(\infty,v,\ell,r),\qquad
 F(2v)\le 2Vp(\infty,2v,\ell,r)+\log(2k).
\]
原时间方向给 \(F(v)-F(2v)/2\le\log(2k)\)。两压强之差上端为
\(3\log(2k)/(2V)\)。逐倍求和即得 (T138) 的倍距版。一般 \(w\) 从 \([w/2,w]\) 内倍距点用单调性取得，可缩小 \(c_*\)。

## 2　任意长宽比下一致有限的低根数

对每张 \(Z_{L'}\) 及普通表，有常数 \(\eta_0>0\) 使
\[
 \begin{split}
 E_{k+1}^{L'}(\ell,r,w)&\ge\eta_0,\\
 S_{\ell,r,w}^{L'}(\delta_* w)&\le C_{\delta_*}
       \qquad(w\ge r\ge\ell\ge S_0,\quad\delta_*=1/16).
 \end{split}                                                    \tag{T139}
\]
第二式先证。若 \(r\le\delta_*w/8\)，取 \(v=2^j r\in[\delta_*w/4,\delta_*w/2]\)。由 (T137) 在 \(2v\) 得 \(S_{\ell,r,2v}(v)\le\log(2k)\)。按[矩形 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md) 把空间 \(2v\) 延至 \(w\)，损失至多 \((w-v)/v\)，再把时长增至 \(\delta_* w\)。若 \(r>\delta_*w/8\)，置 \(v=\delta_* w/16\)。当 \(\ell\le v\) 时由 (B2) 在 \(\ell,2v,2v\) 给出同一上端，再逐轴以 (X2) 延至 \(r,w\)，两乘数均一致有界。当 \(\ell>v\) 时已在固定紧比例内。上述 \(S\) 均为真空归一的对数迹，(X2) 直接适用于有同一首指数的辅助表。

第一式在 \(w=v=2^jr\) 由 (T137) 和外幂 (46) 立即得出。尾概率至多 \(C e^{-\gamma v/k}\)，首项概率至少 \(1/(2k)\)。一般取 \(v\le w\le2v\) 的倍距点，置 \(d=v/2\)，
\[
 g(u)=u\ell r[p(\infty,u,\ell,r)-p(\infty,\infty,\ell,r)].
\]
由[矩形 (X1)](../../2026-12-12/physical-thermal85/RECTANGLES.md)，
\((v-d)g(d)\le S_{\ell,r,v}(d)\le C_{\delta_*}\)，使用了 \(g\) 非增和已证第二式。由[角度 (2)](../../2026-12-12/physical-cooling85/ANGLE.md) 左端
\[
  E_{k+1}^{L'}(\ell,r,w)\ge
  \frac{v-d}{w-d}E_{k+1}^{L'}(\ell,r,v)-g(d)
    \ \ge\ \tfrac13 E_{k+1}^{L'}(\ell,r,v)-O(1/v).
\]
故放大 \(S_0\) 即可。缺项按秩恒定处理。

对任一三元组 \(w'\)，取遍有限的 \(L'\)。各向同性三元组包含于某一 \(L'\)，故可取统一的整数 \(K=\max_{L'}k_{L'}\)，使此块至多有 \(K\) 个能量低于 \(\eta_0\)。对非各向同性块，按 [FROZEN (47)](../physical-flux88/FROZEN.md) 取其中的 \(k'\ge k_{C\oplus0}\)，用 (T139) 即得本块首项能量的共同正下界。必要时减小 \(\eta_0\)。由 [DUAL (28)](../physical-confinement86/DUAL.md) 及 (T139) 第二式，各块在时长 \(\delta_* w\) 的普通首根归一迹统一有界。因而当传播长度 \(Y\) 满足
\(\max(\ell,r,w)\le8Y\)，其余长度都至少 \(S_0\) 时，每一块有
\[
 e^{-YB(\ell,r,w)}N(w';Y,\ell,r,w)
  =\sum_{i=1}^{K}e^{-Y E_{w',i}}+O(e^{-\eta_0Y/2}).              \tag{T140}
\]
可补零项。本节没有要求前 \(K\) 个都靠近零，也没有在窄盒给它们预分配拓扑型。

## 3　有两种归一的横向延长

沿用 [TENSION](../physical-flux88/TENSION.md) 的
\(M=M_a=c^2N(a,0,0)+\sum_{u,v}N(a,u,v)\)。
固定 \(t,x,z\)，以 \(Y=y\) 为变量。由 (57) 作换轴并用 (T140)，有
\[
 e^{-YB(t,x,z)}M(t,x;Y,z)
      =\sum_{i=1}^{d} b_i e^{-Y E_i}+O(e^{-\eta Y}),
             \qquad E_i\ge0,\quad\eta=\eta_0/2.                \tag{T141}
\]
\(d\ge1\) 为只与 \(C,K\) 有关的常数，\(b_i,E_i\) 与 \(Y\) 无关。要求
\(t,x,z\ge S_0,\ \max(t,x,z)\le8Y\)。交换 \(y,z\) 时同样成立，可用保定向的带符号坐标置换。有限和的系数可复。

若 \(Y\in[U/2,4U]\) 都满足上述条件，且所估正函数 \(Q(Y)\) 与 (T141) 左边之比在 \([1/2,2]\) 内，即二者只差这样的正因子，则
\[
 \sup_{Y\in[U,4U]}Q(Y)
 \le C_1\Big(\sup_{Y\in[U/2,U]}Q(Y)+e^{-\eta U/2}\Big).           \tag{T142}
\]
若只延至 \(2U\)，条件也只需至 \(2U\)。证明是 [TENSION §2](../physical-flux88/TENSION.md) 同一递推，取
\(n=\lceil 2d(Y-U/2)/U\rceil\le7d\)，以 \(U/2\) 为起点，步长 \((Y-U/2)/n\)。首 \(d\) 点皆在旧区间内，特征根在 \([0,1]\)。递推损失只含 \(d\)，目标和旧点的误差均至多 \(O(e^{-\eta U/2})\)。只对 (T141) 的有限主项递推。

以下用两种正函数，令 \(b(y,z)=yz\,p(\infty,\infty,y,z)\)，
\[
 P(t,x;y,z)=e^{-tx b(y,z)}M(t,x;y,z),\qquad
 H(t,x;y,z)=e^{-tB(x,y,z)}M(t,x;y,z).
\]
有 \(H\le P\le M\)，且
\[
 \begin{split}
 P(pt,qx;y,z)&\le P(t,x;y,z)^{pq} &&(p,q\ge1),\\
 H(pt,x;y,z)&\le H(t,x;y,z)^p &&(p\ge1).
 \end{split}                                                     \tag{T143}
\]
第一式因减去的指数对 \(t,x\) 双线性，直接由 (66) 得到。第二式只延长时间。下两节分别使用，始终不把 \(H\) 交换 \(t,x\)。

## 4　双向加倍，覆盖多项式宽度

取充分大的 \(S\ge\max(S_0,16)\)，\(X=2^j S\)，定义
\[
 U(X)=16X^2/S,\qquad A_X=\sup_{S\le y,z\le U(X)}P(X,X;y,z).
\]
在 \(X=S\) 只需 \(S\le y,z\le16S\)。此紧比例内 [FROZEN (46)](../physical-flux88/FROZEN.md) 给每个 \((a,u,v)\) 扇区的低根数为零，且 \(S B(S,y,z)\) 指数小。故因 \(P\le M\)，有 \(A_S\le e^{-\sigma S}\)，其中 \(\sigma>0\) 固定。置 \(U=U(X)\)。在旧横宽上先用 (T143)，得 \(P(2X,2X)\le A_X^4\)。随后把 \(y\) 从区间 \([U/2,U]\) 延至 \(4U\)，再对 \(z\) 同做一次，另一条横轴允许已长至 \(4U\)。

检验 (T142) 的归一。第一步以 \(Y=y\) 为例，\(\max(2X,z)\le4U\le8Y\)。由 (T141) 换用 \(P\)，正因子的对数为
\[
 4X^2Yz\,[p(\infty,2X,2X,z)-p(\infty,\infty,Y,z)] .             \tag{T144}
\]
当 \(z\le X\) 时，两压强都在 \(p(\infty,\infty,\infty,z)\) 与
\(p(\infty,X,X,z)\) 之间。两端差由[固定一根周期 (B4)](../../2026-12-12/physical-thermal85/FROZEN.md) 至多 \(C e^{-cX}/(zX^3)\)。当 \(z>X\) 时，两项都在零与 \(p(\infty,X,X,X)\) 之间，由 [PLATEAU (61)](../physical-scale88/PLATEAU.md) 亦指数小。前置体积至多 \(64 X^6\)。故 (T144) 的绝对值一致小于 \(\log2\)。交换 \(y,z\) 仍成立。由两次 (T142) 得
\[
           A_{2X}\le C_2(A_X^4+e^{-8\eta X^2/S}).                \tag{T145}
\]
置 \(G_X=\min\{2\eta/S,-X^{-2}\log A_X\}\)，则
\(G_{2X}\ge G_X-\log(2C_2)/(4X^2)\)，可取 \(C_2\ge1\)。因总损失 \(\le\log(2C_2)/(3S^2)\)，而 \(G_S\ge\min(2\eta,\sigma)/S\)，取大 \(S\) 即得 \(A_X\le e^{-\beta_0 X^2/S}\)，其中 \(\beta_0>0\) 可独立于再增大的 \(S\)。对任意 \(x\ge S\)，选 \(X\le x<2X\)，由 (T143) 上推到 \(t=x\) 后改用 \(H\)，得到
\[
       \sup_{S\le y,z\le 4x^2/S}H(x,x;y,z)\le e^{-\beta_0 x^2/S}.
                                                                    \tag{T146}
\]

## 5　只延长时间，覆盖任意宽度

固定 \(x\ge S\)，令 \(U_j=4\cdot2^j x^2/S\)，\(t_j=2^j x\)，
\[
      A'_j=\sup_{S\le y,z\le U_j} H(t_j,x;y,z).
\]
初值用 (T146)。在旧横宽上以 (T143) 把时长加倍。置 \(t=2t_j\)，\(U=U_j=2tx/S\)。仍然先后延长 \(y,z\)，这次各从 \([U/2,U]\) 至 \(2U\)。因 \(x\ge S\ge16\)，有 \(x\le t\le U/2\le Y\)，\(\max(t,x,z)\le2U\le4Y\)。由 (T141) 换用 \(H\) 时正因子的对数为
\[
            txYz\,[p(\infty,t,x,z)-p(\infty,Y,x,z)].            \tag{T147}
\]
当 \(z\ge t\) 时，压强之差至多 \(Ce^{-ct}/(xt^3)\)，理由是两项都夹在 \(p(\infty,\infty,\infty,x)\) 与 \(p(\infty,t,t,x)\) 之间，仍用 (B4)。乘回体积至多 \(C(Yz/t^2)e^{-ct}\le C x^2e^{-ct}\)。当 \(z<t\) 时，(T138) 以 \(x,z\) 为固定两根，差至多 \(Ce^{-ct}/(t^2xz)\)，所以 (T147) 至多 \(C(Y/t)e^{-ct}\le Cxe^{-ct}\)。均可取绝对值小于 \(\log2\)，另一横轴同理。故两次 (T142) 给
\[
           A'_{j+1}\le C_3\big((A'_j)^2+e^{-\eta U_j/2}\big).    \tag{T148}
\]
由于 \(U_j/2=t_{j+1}x/S\)，
\(G'_j=\min\{\eta/S,-(t_jx)^{-1}\log A'_j\}\) 满足
\(G'_{j+1}\ge G'_j-\log(2C_3)/(t_{j+1}x)\)，取 \(C_3\ge1\)。
总损失至多 \(\log(2C_3)/x^2\le\log(2C_3)/S^2\)。再增大并固定 \(S\)，得到
\(A'_j\le e^{-\beta t_j x}\)，\(\beta>0\) 为共同常数。

任意 \(y,z\ge S\) 可取有限 \(j\) 使 \(y,z\le U_j\)。每个非空目标扇区的项 \(e^{-t_j E_{(a,u,v),1}}\) 均以正整数重数出现于 \(H\)。与上述上端比较即得 (T136)。还可在全部
\(t\ge \max\{x,S\max(y,z)/(2x)\}\) 由 (T143) 得
\[
             H(t,x;y,z)\le e^{-\beta tx}.                        \tag{T149}
\]
最后两步均使用同一普通首根。这里没有得到固定短时间、任意大横截面的绝对扇区热迹上端，也没有把线性通量能量称作局域质量隙或任意矩形 Wilson 环的面积律。
