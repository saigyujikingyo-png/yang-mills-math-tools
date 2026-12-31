# 在相邻三个圆上分开总长和平移的得分

## 1　格点核、归一和所需的三片接口

固定空间、裸作用和格距 \(a\)，取[原 Gauss 投影的时间转移](../relative-pressure61/PRESSURE.md)。按最大本征值归一的转移记为 \(T\)，原空间片上的核用积 Haar 测度。令
\[
    K_l=T^{l/a},\qquad S(l)=\log\operatorname{Tr}K_l,\qquad
    J=J_R(t)=S(t)+S(2R-t)-2S(R).
\]
实格点 \(l>0\) 有逐点正的实对称核。正谱的实幂与导数仅作 Hilbert–Schmidt 空间内的估计，零谱在所有正时均置零。以下 \(R\) 为原物理周期，\(1\le t\le K\log R\)，\(K\) 固定。选
\[
  s=a\lceil t/(2a)\rceil+2,\qquad 0<\sigma\le 1/4,\qquad
  m=-S'(R),\quad C_l=e^{ml}K_l,\quad Z_*=e^{mR+S(R)} .
\]
单位一和 \(\sigma\) 都是整数格步。记
\[
 z(u)=\operatorname{Tr} C_{R+u}/Z_*,
 \qquad \widetilde S(l)=S(l)-S(R)+m(l-R).
\]
则 \(z(0)=1,\ z'(0)=0,\ \log z(u)=\widetilde S(R+u)\)。凸性给
\[
  0\le\widetilde S(l)\le J\quad(t\le l\le 2R-t),\qquad
    \|C_l/\sqrt{Z_*}\|_{\rm HS}=\exp[\widetilde S(2l)/2].           \tag{F1}
\]
全文的 \(O_R\) 允许依赖固定盒上 \(J\) 的共同有限上界、\(K\) 及固定的带宽选择，不依赖 \(S(R),m\) 的上界。应用于反证时只取具有上述 \(J\) 上界的细格。每盒的细化阈值可以任意依赖该盒。取 \(\sigma\) 为向下对齐固定小正数的格点，先使 \(a\) 足够小，再使该正数足够小。

定义混合核和它的有界差商
\[
  W_l=\tfrac12(C_l+C_{l+\sigma}),\qquad
  f_l=\frac{C_{l+\sigma}-C_l}{\sigma W_l},\qquad |f_l|\le 2/\sigma .
                                                                    \tag{F2}
\]
比值均为实格点上逐核取值。以下写 \(c=R-\sigma-l\)，空隙满足 \(l,c>0\)。同一两片和三片概率为
\[
 \begin{split}
 N&=\tfrac14[z(-\sigma)+2+z(\sigma)],\\
 p_l(x,y)&=\frac{W_l(x,y)W_c(y,x)}{N Z_*},\\
 \omega_l(x,y,y')&=\frac{W_l(x,y)C_a(y,y')W_{c-a}(y',x)}{N Z_*},\\
 H_l^2&=\int(\sqrt{\omega_l}-\sqrt{\omega_l^\top})^2,\qquad
                  \omega_l^\top(x,y,y')=\omega_l(x,y',y).
 \end{split}                                                        \tag{F3}
\]
三片式要求 \(c>a\)。\(N\ge1\) 由 (F1)。下文使用的输入仅为
\[
           \sum_{l=s,s+a,\ldots,s+1-a} H_l^2
                     \le C_0 J+o_R(1).                              \tag{F4}
\]
其中 \(C_0\) 不随 \(R,t,\sigma\) 变化，余项可先固定小 \(\sigma\) 再细化。

为使用[单圆三片界](../arc-pressure62/ARC.md)，把 \(\omega_l\) 按 \(i,j\in\{0,1\}\) 展开。四份的权是
\(z((i+j-1)\sigma)/(4N)\)，与 \(l\) 无关。每份是周期 \(R'=R+(i+j-1)\sigma\)、近臂 \(l+i\sigma\) 的真实三片概率。因平方 Hellinger 距离联合凸，对每一份证明相应的 (F4) 即可。[单圆上界 (3)](../arc-pressure62/ARC.md) 给的是 \(J_{R'}(2s+2i\sigma)/2\) 加细化余项。将 \(S\) 换成 \(\widetilde S\) 后，近端 \(2s+2i\sigma\) 在 \([t,R]\) 内，远端 \(2R'-2s-2i\sigma\) 在 \([R,2R-t]\) 内，中项非负。由两侧单调性，\(J_{R'}(2s+2i\sigma)\le J\)，所以 \(C_0=1/2\) 即可。三张圆使用同一空间与同一裸作用。仅原长度 \(R\) 需要有带源收敛。

## 2　混合的作用与正桥投影

记
\[
 A_l=\int p_l f_l^2,\qquad
 V_\sigma=\frac{z'(\sigma)-z'(-\sigma)}{2\sigma N},\qquad
 B_\sigma=\frac{z(\sigma)-2+z(-\sigma)}{\sigma^2 N}.                \tag{F5}
\]
\(A_l\) 是差商得分的二次矩。\(V_\sigma,B_\sigma\) 记录总长的变化。后面将减去这份共同费用。由于 \(N=1+O_R(\sigma^2)\) 且 \(z\) 有一致的四阶导数上界，
\[
                V_\sigma-B_\sigma=O_R(\sigma^2).                   \tag{F6}
\]
导数上界直接来自 (F1)。谱表示给
\(|z(u+iv)|\le z(u)\)，在 \(u=0\) 周围固定宽度使用 Cauchy 估计。

由 \(W_l C_a=W_{l+a}\) 的算子恒等式，\(\omega_l\) 的两边缘是 \(p_l,p_{l+a}\)，且
\[
 \begin{split}
 E_{\omega_l}[f_l(x,y)\mid x,y']&=f_{l+a}(x,y'),\\
 E_{\omega_l}|f_l(x,y)-f_{l+a}(x,y')|^2&=A_l-A_{l+a}\ge0 .           \tag{F7}
 \end{split}
\]
确切地说，将条件密度中的 \(W_l\) 约去，再对 \(y\) 积分，即得到分子有限差的传播。这个投影适用于一切可选 \(l\)，故即使只在一段固定的物理短区间估计 \(A_l\)，也可把上端沿正弧传到很远。

## 3　同一对片上换时间参数

在 \(s\le l\le s+1\) 及其固定小邻域，两个核 \(C_{l+i\sigma}\)、\(C_{c+j\sigma}\) 除以 \(\sqrt{Z_*}\) 之后，在固定宽度复圆盘中都有一致 Hilbert–Schmidt 上界。对 \(l\) 的实部用 (F1)，虚部不改范数。Cauchy 给任意固定阶导数界。特别在每个这样的区间上，可取共同非负包络 \(G\)，使
\[
  \|G\|_2\le C_R,\qquad
  |D_u|+|D'_u|+|D''_u|\le G,\qquad D_u=C_u/\sqrt{Z_*}.              \tag{F8}
\]
例如用有限个半径固定的实区间覆盖，把每个区间左端的绝对值加该区间中下一阶导数绝对值的积分，再对所需阶数相加。Hilbert–Schmidt 范数就是 \(L^2(dx\,dy)\) 范数。这也选定几乎处处有实 Taylor 公式的代表元，实网格正性只需在有限多个时距保持。

在有固定余量的子区间，对网格 \(u,u+a\) 有点态界
\[
                  |\sqrt{D_{u+a}}-\sqrt{D_u}|^2\le C a^2G .         \tag{F9}
\]
这里 \(C\) 只依赖区间余量。若 \(G=0\) 即得。否则在 \(D_u'\) 所指的下降方向，选距离为整数格步的邻点，以其非负性估计
\(|D_u'|\le D_u/h+hG/2\)。将 \(h\) 取为 \(\sqrt{D_u/G}\) 向上对齐的正格步，至多取固定余量的一半。超过余量的情形直接用 \(|D_u'|\le G\)。合并有
\(|D_u'|\le C(\sqrt{D_u G}+aG)\)。
用一步 Taylor 估计，若 \(D_u\ge a^2G\)，除以根号和。若 \(D_u<a^2G\)，则 \(D_{u+a}\le C a^2G\)。这证明 (F9)，未用分数步的点态正性。

令 \(v=(\sqrt{D_l},\sqrt{D_{l+\sigma}})\) 且 \(v_+\) 为 \(l\) 换成 \(l+a\) 的向量。则 \(f_l\) 是 \(v/|v|\) 两个坐标平方之差的 \(2/\sigma\) 倍。由
\(|v_+||v_+/|v_+|-v/|v||\le2|v_+-v|\)，
有
\[
  \frac{W_{l+a}}{\sqrt{Z_*}}|f_{l+a}-f_l|^2
        \le C a^2G/\sigma^2,\qquad
  \|f_{l+a}-f_l\|_{L^2(p_{l+a})}\le C_R a/\sigma.                  \tag{F10}
\]
第二式配 \(W_{c-a}/\sqrt{Z_*}\)，用 (F1)、(F8) 与 Cauchy。与 (F7) 的正桥增量相比，此处两个得分在**同一** \((x,y')\) 上计算。取 \(\sigma\) 与 \(a\) 同阶将使这一步丢失所需的小量。

## 4　得分与短圆移动的配对

在 \(s\le l\le s+1-a\) 写 \(p'_l\) 为沿 \(l\) 增大而 \(c\) 同时缩短的导数。它只是把谱幂相乘后在 \(L^1\) 中求导。由 (F1) 及核的导数界，
\[
 \left\|\frac{p_{l+a}-p_l}{a}-p'_l\right\|_1\le C_R a,\qquad
 \left\|\frac{W'_l-f_lW_l}{\sqrt{Z_*}}\right\|_2\le C_R\sigma^2 .
                                                                    \tag{F11}
\]
后式是梯形公式。导数端点均值减去区间导数均值，误差用 \(C_l/\sqrt{Z_*}\) 的三阶导数计。

将 \(p'_l\) 展开，正臂用梯形公式与 \(|f_l|\le2/\sigma\)。另一臂的项精确等于
\[
 \frac{1}{N Z_*}\int (f_lW_l)(x,y)\,W'_c(y,x)\,dx\,dy
      =\frac{z'(\sigma)-z'(-\sigma)}{2\sigma N}=V_\sigma .
\]
这是两个不同长度的分子作差，中央两个导数项相消。因此
\[
 \int f_l\frac{p_{l+a}-p_l}{a}
      = A_l-V_\sigma + O_R(\sigma+a/\sigma).                       \tag{F12}
\]
这里已经用到了总长恒定。若仅改变近臂，仍有一项 \(V_\sigma\) 需要处理。

## 5　一段格步的倒数和

令 \(\Delta=f_l(x,y')-f_l(x,y)\)。它在交换两邻片时反号。由 (F3)、Cauchy 以及 \((\sqrt\omega+\sqrt{\omega^\top})^2\le2(\omega+\omega^\top)\)，
\[
 \begin{split}
 \left|\int f_l(p_{l+a}-p_l)\right|
   &=\left|\tfrac12\int(\omega_l-\omega_l^\top)\Delta\right|
        \le H_l \|\Delta\|_{L^2(\omega_l)}\\
   &\le H_l\big[\sqrt{A_l-A_{l+a}}+C_R a/\sigma\big].
 \end{split}                                                        \tag{F13}
\]
末式用 (F7) 与 (F10)。设
\(v_l=A_l-V_\sigma-C_R(\sigma+a/\sigma)\)，
取足够大的同一常数使 (F12) 的右端不小于 \(v_l\)。若 \(v_{s+1}\le0\) 则已足够。否则所有 \(v_l\ge v_{s+1}>0\)。把 (F13) 除以 \(v_l\)，左侧至少 \(a\)。因一段长度为一，写 \(\mathcal D=\sum H_l^2\)，再用 Cauchy 得
\[
 \begin{split}
 1&\le\sqrt{\mathcal D}\left[
       \left(\sum_l\frac{v_l-v_{l+a}}{v_l^2}\right)^{1/2}
                            +\frac{C_R\sqrt a}{\sigma v_{s+1}}\right]\\
  &\le\sqrt{\mathcal D}\left[v_{s+1}^{-1/2}
                            +\frac{C_R\sqrt a}{\sigma v_{s+1}}\right].
 \end{split}                                                        \tag{F14}
\]
第二步逐项用
\((v_l-v_{l+a})/v_l^2\le 1/v_{l+a}-1/v_l\)。
乘 \(v_{s+1}\) 并用 \(2\sqrt{\mathcal D v_{s+1}}\le\mathcal D+v_{s+1}\)，两种情形共同给出
\[
 A_{s+1}-V_\sigma\le
      \mathcal D+C_R\left(\sigma+\frac{a+\sqrt{a\mathcal D}}{\sigma}\right).
                                                                    \tag{F15}
\]
常数一来自真实桥的正交投影，不需要比较两个不同分母下的 Fisher 信息。更一般地，若求和段长 \(h\) 为正的整数格步，主项变成 \(\mathcal D/h^2\)，根号误差变成 \(C_R\sqrt{a\mathcal D/h}/\sigma\)，只要 (F8) 在该段统一成立。

由 (F4)、(F6)、(F7)，对 \(s+1\le b\le d<R-\sigma\) 的合法空隙，
\[
 \boxed{\quad A_b+A_d-2B_\sigma
           \le 2C_0 J+O_R(\sigma)+o_{R,\sigma}(1).\quad}            \tag{F16}
\]
右端的最后一项在先固定物理 \(\sigma\) 再细化时趋零。共同总长的二阶项已经相消。下文[两带的同圆位移](DOUBLE.md)把左端实现为可以在原格测试的平方。
