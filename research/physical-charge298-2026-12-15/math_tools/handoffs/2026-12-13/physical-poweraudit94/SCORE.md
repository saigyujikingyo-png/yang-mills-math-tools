# 只累计原圆上的交换费用

本页补充 [STEPS (75)–(80)](../physical-speed94/STEPS.md)、
[FORCE](../physical-speed94/FORCE.md) 和
[完整带移动](../physical-speed94/BANDS.md)。
用 [FISHER](../../2026-12-12/innovations62/FISHER.md) 的投影和倒数和，
把三片交换的计价**全部**留在同一真实 \(R\) 圆。
相邻时长仍用于光滑化一个检验函数和比较远臂的两片律，
不必对邻圆的三片交换或其熵下降取极限。

## 1　可以测试的量

固定 \(R\)，取两条完整时间带，宽度和为 \(w\)，空弧长为 \(b,d\)，
\(b+w+d=R\)。带内任意联合读数为 \(U\)，\(\|U\|_\infty\le C_R\)，
定义 \(M_U(b)=\mathbb E_{R,b}U\)，带内的读法保持不变。
对固定 \(l,h>0\)，假设
\[
             l+h\le b,\qquad d\ge R/2+c,\qquad c>0 .
\]
各处实际格长对齐。记 \(H_s^2\) 为 [STEPS (80)](../physical-speed94/STEPS.md)
在 \(b=s\)、步长 \(a\) 的真实三片平方 Hellinger，取两个平方根之差的平方，
并置
\[
   \mathcal D_{l,h}=\tfrac12\sum_{s=l,l+a,\ldots,l+h-2a} H_s^2
       \ \le\ \sum_s Q^-(s,a)\ \le\ G_R(l)-G_R(l+h).                  \tag{U1}
\]
在固定盒稍短正热圆的原上端下，有
\[
 \boxed{\quad
   |M_U'(b)|\ \le\ 
        \sqrt{\operatorname{Var}_{R,b}(U)}\,
                         \frac{\sqrt{\mathcal D_{l,h}}}{h}
                               +o_{a;R}(1) .\quad}                   \tag{U2}
\]
导数以两个空弧的谱幂在该实点相反移动来计算。
实相邻格步的差商可以替代导数，误差 \(O_R(a)\)。
\(o_{a;R}(1)\) 对有给定 \(C_R\) 的读数一致。
本文证明的是对每个固定盒取细格的上端，
没有给出对随 \(R\) 增长的 \(C_R\) 一致的细化速率。

## 2　近臂用带中心质量的对称差商

沿 FISHER 记 \(m=e_R,\ C_s=e^{ms}K_s,\ Z_*=\operatorname{Tr} C_R\)，
\(z(u)=\operatorname{Tr} C_{R+u}/Z_*\)，故 \(z(0)=1,\ z'(0)=0\)，
\(V=z''(0)=\operatorname{Var}_{\nu_R}E\)。
令 \(p_s=C_s C_{R-s}/Z_*\) 表示两核按同一端片对的逐点乘积。
本页所有未注明的核比也都逐点取。
取 \(0<\sigma\ll1\) 为 \(2a\) 的整数倍，先对齐固定目标值，最后送到零。
记 \(\epsilon=\sqrt{\sigma}\) 并定义
\[
  W_s^\circ=\tfrac12(C_{s-\sigma}+C_{s+\sigma}),\qquad
  W_s=(1-\epsilon)C_s+\epsilon W_s^\circ,\qquad
  f_s=\frac{C_{s+\sigma}-C_{s-\sigma}}{2\sigma W_s},\qquad
  A_s=\int f_s^2 W_s C_{R-s}/Z_* .
\]
这里 \(W_s\ge(1-\epsilon) C_s\)，\(|f_s|\le1/(\sigma\epsilon)\)。
\(A_s\) 不除以混合圆的质量。
在涉及的任意离端点有固定余量的实时间区间，
\(C_s/\sqrt{Z_*}\) 的有限阶导数有共同 Hilbert–Schmidt 上端。
这由原短圆输入和正谱的实幂直接给出，参见 FISHER (F1)、(F8)。
\(Z_*\) 和固定长度上 \(\|C_s\|_{\rm op}\) 也在固定盒上有共同上端，
因为 \(m\) 由 \(\log Z(R/2)\) 控制。
下文的 \(O_R\) 可依赖所有固定长度余量。

记 \(\omega_s=C_s(x,y)C_{2a}(y,y')C_{R-s-2a}(y',x)/Z_*\)。
只在计算条件方差时把第一个 \(C_s\) 换成 \(W_s\)。
在换过的有限正测度下，
\(\mathbb E[f_s(x,y)\mid x,y']=f_{s+2a}(x,y')\)，
因为分子和分母都与 \(C_{2a}\) 精确合成。故 \(A_s\) 递减，
而在**未换过的**概率下有
\[
   \mathbb E_{\omega_s}|f_s(x,y)-f_{s+2a}(x,y')|^2
                     \le (A_s-A_{s+2a})/(1-\epsilon).               \tag{U3}
\]
在同一对片上，固定 \(\sigma\) 时另有
\[
        \|f_{s+2a}-f_s\|_{L^2(p_{s+2a})}\le C_{R,\sigma} a .
\]
为核实此式，取正格三坐标
\[
 v_s=(\sqrt{\epsilon C_{s-\sigma}/2},
       \sqrt{(1-\epsilon)C_s},\sqrt{\epsilon C_{s+\sigma}/2}).
\]
\(f_s\) 是 \(v_s/|v_s|\) 中末、首两个坐标平方差的
\(1/(\sigma\epsilon)\) 倍。按 FISHER (F9)，
\(|v_{s+2a}-v_s|^2/\sqrt{Z_*}\le C_R a^2 G\)，其中 \(\|G\|_2\le C_R\)。
该式只用真实格点正性，在导数下降的方向取一步以上的实际格距作 Taylor。
再用 \(|v'|\,|v'/|v'|-v/|v||\le2|v'-v|\)，
\(C_{s+2a}\le W_{s+2a}/(1-\epsilon)\) 及另一臂的二范数上端。

与真实两片的差商配对可得
\[
    \int f_s\,\frac{p_{s+2a}-p_s}{2a}
             =A_s-V+O_R\big(\sqrt\sigma+a/(\sigma\epsilon)\big).     \tag{U4}
\]
确实先换成导数，误差由 \(\|f_s\|_\infty\) 和核的二阶导上端给出。
在近臂项中把 \(C'_s\) 换成 \(W_s f_s\)，
核的 Hilbert–Schmidt 误差 \(O_R(\sigma^2)\) 再乘幅度界后为 \(O_R(\sqrt\sigma)\)。
远臂项使用
\[
    \|f_s C_s-C'_s\|_{\rm HS}\le
           O_R(\sigma^2)+\|f_s\|_\infty O_R(\epsilon\sigma^2)
          =O_R(\sigma),\qquad
    \int C'_s C'_{R-s}/Z_*=V .
\]
第二项在 \(p_s'\) 中带负号。

用交换反对称性及 (U3)，在真实圆上有
\[
  \left|\int f_s(p_{s+2a}-p_s)\right|
     \le H_s\left[
          \sqrt{\frac{A_s-A_{s+2a}}{1-\epsilon}}+C_{R,\sigma}a\right].
\]
令 \(v_s=A_s-V-C_R(\sqrt\sigma+a/(\sigma\epsilon))\)，
此处的标量 \(v_s\) 与上面的三坐标向量分开使用。
若 \(v_{l+h}\le0\) 则已够。否则用 (U4) 后除以 \(v_s>0\)，
以半权沿所有格点求和，得到
\[
 h-a\le\sqrt{\mathcal D_{l,h}}\left[
     \frac1{\sqrt{(1-\epsilon)v_{l+h}}}
       +\frac{C_{R,\sigma}\sqrt{a h}}{v_{l+h}}\right].
\]
这里分别沿两个奇偶子列望远镜，
\(\tfrac12\sum_s(v_s-v_{s+2a})/v_s^2\le1/v_{l+h}\)。
\(\mathcal D_{l,h}\) 由 (U1) 及原短圆界在固定盒一致有界。
解关于 \(\sqrt{v_{l+h}}\) 的二次不等式，再用 \(A_b\le A_{l+h}\)，得
\[
   \mathbb E_{p_b} f_b^2\le\frac{A_b}{1-\epsilon}
        \le V+\frac{\mathcal D_{l,h}}{h^2}
                           +O_R(\sqrt\sigma)+o_{a;R,\sigma}(1).      \tag{U5}
\]

## 3　远臂只付总热谱方差

在 \(d\) 使用另一函数
\[
             g_d=\frac{C_{d+\sigma}-C_{d-\sigma}}{2\sigma W_d^\circ}.
\]
其幅度至多 \(1/\sigma\)，并有
\(\|C_d g_d-C_d'\|_{\rm HS}=O_R(\sigma)\)。
令 \(a_\pm=C_{d\pm\sigma} C_{R-d}/Z_*\)，质量为 \(z(\pm\sigma)\)。
由两正数的对数不等式
\[
 \int g_d^2 W_d^\circ C_{R-d}/Z_*
     =\frac1{2\sigma^2}\int\frac{(a_+-a_-)^2}{a_++a_-}
     \le\frac1{4\sigma^2}\int(a_+-a_-)\log(a_+/a_-)
     \le V+O_R(\sigma^2).                                         \tag{U6}
\]
最后一步先把两测度各自归一，
得到 \(z(\sigma),z(-\sigma)\) 加权的两个方向相对熵，
以及 \((z(\sigma)-z(-\sigma))\log(z(\sigma)/z(-\sigma))\)。
因 \(R-d\le(R-\sigma)/2\)，[STEPS (75)](../physical-speed94/STEPS.md)
分别将两方向相对熵上控为 \(\nu_{R+\sigma},\nu_{R-\sigma}\) 的对应量。
两者之和恰为
\(2\sigma[(\log z)'(\sigma)-(\log z)'(-\sigma)]
       =4\sigma^2 V+O_R(\sigma^4)\)，
每项非负，权重为 \(1+O_R(\sigma^2)\)。
这里不需要比较相邻两片密度的点态上下端。

还须把 (U6) 的分母换回真实远臂。
令 \(j=\lceil\sigma^{-1/2}\rceil\) 并将 \(W_d^\circ\) 的步长写出，
由二阶项抵消和四阶导的上端，
\[
 W_{d,\sigma}^\circ=(1-j^{-2}) C_d+j^{-2}W_{d,j\sigma}^\circ+E,
                      \qquad \|E\|_{\rm HS}=O_R(j^2\sigma^4).
\]
较长步 \(j\sigma\) 仍取真实格点，所以中间一项非负。
把上式乘 \(g_d^2 C_{R-d}/Z_*\) 积分，误差为
\(O_R(j^2\sigma^2)=O_R(\sigma)\)。于是
\[
                          \mathbb E_{p_d}g_d^2\le V+O_R(\sigma).     \tag{U7}
\]
直接用二阶导的绝对上端会在乘 \(1/\sigma^2\) 后留下常量。

## 4　同圆相反移动

按带的方向顺次把 \(f_b,g_d\) 放在相应空弧的两端片上。
两带读数的完整原律记为 \(\mu_b\)。
用 \(\|C_b f_b-C'_b\|_{\rm HS}+\|C_d g_d-C'_d\|_{\rm HS}=O_R(\sigma)\)
作两次配对得
\[
    \mathbb E_{\mu_b} f_b g_d=V+O_R(\sigma),\qquad
    M_U'(b)=\mathbb E_{\mu_b}[(U-\mathbb E_{\mu_b}U)(f_b-g_d)]
                                           +O_R(\sigma) .
\]
第一式先把两条带的内部完全积分，剩 \(C_{w_1},C_{w_2}\)，
两空弧代入导数后同一总长的二阶迹恰为 \(V\)。
第二式中均值按当前点固定，常数的导数为零。
读数可以联合依赖两带，取绝对值只付至多 \(2C_R\)。
核误差用一个空弧的 Hilbert–Schmidt 范数乘另一个，
两带权积分后用算子范数即可。若带宽为零，使用恒等算子闭合。

由 (U5)、(U7) 和交叉项，两个总热谱方差恰好抵消。
用同一 \(\mu_b\) 的 Cauchy，先固定小目标 \(\sigma\) 后细化，
再令目标趋零，得到 (U2)。若用否证子列，
所有带宽、空弧长和格步的舍入均可按固定盒的共同余量处理。

## 5　代入原相见证

沿 [WINDOW §1–4](../../2026-12-12/physical-audit84/WINDOW.md)
的正窗见证，取 \(0<e_0<g_1<g\) 与 \(\eta([e_0,g_1])\ge c>0\)。
\(Q_x=\int e^{-x\omega}\,d\eta(\omega)\) 满足
\[
             Q'_{x+1}-Q'_x=\int\omega(1-e^{-\omega})e^{-x\omega}d\eta
                               \ge c'e^{-g_1 x}.
\]
所有频率符号都给非负被积函数。取 \(h=1,\ x=l+1\)，
则 \(b=x\) 或 \(x+1\) 至少有一处 \(|Q'_b|\ge c''e^{-g_1 l}\)。
在 \(l\le K\log R\) 内按 WINDOW §4 把两带乘积减去两份整体向负时间
平移的副本，系数为 \(1,-2,1\)。副本完全放在负带内，
故改变正空弧时其均值不变。
取同一 \(M=(R/2)^3\) 份空间平移作和，导数信号至少
\(c M e^{-g_1 l}\)，同一真实布局的方差至多 \(C M(1+l)^3\)。
负带扩大 \(O(1+l)\)，在此范围 \(d\ge R/2+1\) 仍然成立。
较远的 \(l\) 只取单个两带乘积，方差至多一。
若 \(l\le R/2-C_g\)，固定 \(C_g\) 足够大使 \(d\ge R/2+1\)。
取 \(2K(g-g_1)>3\)，(U2) 给
\[
   \boxed{\quad
       \mathcal D_{l,1}\ \ge\ c_g R^3 e^{-2gl},
            \qquad 3\le l\le R/2-C_g,\quad l\in\mathbb Z .\quad}     \tag{U8}
\]
该结论与 (U1) 直接使用同一个 \(R\) 和同一个整数 \(l\)，
同时给原圆的三片 Hellinger 和、条件 KL 和以及 \(G_R\) 下降的必要下端。
本节沿用 WINDOW 的正窗与同圆二矩输入，未把满支撑或二矩估计当作自动成立。
本文没有证明所需的统一指数上端。
