# 联合短时上端仍允许低温一阶幂

**定理。** 存在一张四轴置换对称的配分表，对所有严格正的实周期同时成立。任一时间方向、任一有限空间都有离散正热迹、正整数重数、唯一真空和严格正的平衡核。固定横截面后用同一能谱取所有实热时长。按[第 84 轮 (U1)](../../2026-12-12/physical-axis84/UV.md)的记号，若所有边至少为 \(s\)，\(0<s\le1\)，则
\[
 \begin{split}
 H_{\mathbf L}(t)&\le C V s^{-3}(1+\log(1/s)),\\
 0\le p(\mathbf l)-p_\infty
          &\le C s^{-3}(1+\log(1/s))\sum_i l_i^{-1}.
 \end{split}                                                       \tag{D12}
\]
其中 \(p_\infty=0,\ V=L_1L_2L_3\)。然而
\[
 \boxed{\quad e_p(t)=t\,p(t,\infty,\infty,\infty)
                  =\frac{\pi}{t}+\frac{26\pi^2}{90t^3}.\quad}      \tag{D13}
\]
因此即使加入联合紫外上端，也不能把[第 85 轮 COOL (9)](../../2026-12-12/physical-cooling85/COOL.md)改成 \(o(t^{-1})\)。这只检验上述矩形热谱假设。没有构造共同的四维局域 Wilson 场。[TRANSLATION](TRANSLATION.md) 给出最简单的空间平移与能动量锥实现。[BOOST](BOOST.md) 保持全部矩形配分和能量不变，并在热力学极限恢复固定斜周期的旋转公式。

## 1　一个对称振子因子

记 \(U=\prod_i l_i\)、\(\Theta_l(u)=\sum_{n\in\mathbb Z}\exp[-4\pi^2u n^2/l^2]\)。定义
\[
 \begin{split}
 I&=\frac12\int_0^\infty
    [\Theta_1(u)-(4\pi u)^{-1/2}-1+e^{-u}]\,\frac{du}{u},\\
 \log D(\mathbf l)&=-I+\frac12\int_0^\infty
    \left[\prod_i\Theta_{l_i}(u)-\frac{U}{(4\pi u)^2}
                                  -1+e^{-u}\right]\frac{du}{u}.
 \end{split}                                                       \tag{D14}
\]
高斯周期和给 \(\Theta_l=l(4\pi u)^{-1/2}\sum_{k\in\mathbb Z}e^{-k^2l^2/(4u)}\)，两个积分都收敛。任取一根轴为 \(t\)，令另外三根为 \(\mathbf L\)，
\[
 \begin{split}
 C(\mathbf L)&=\frac{V}{2\pi^2}
         \sum_{\mathbf k\in\mathbb Z^3\setminus0}
                  \big(\sum_i k_i^2 L_i^2\big)^{-2},\\
 p_{\mathbf n}&=2\pi(n_1/L_1,n_2/L_2,n_3/L_3),\\
 S^0_{\mathbf L}(t)&=\sum_{\mathbf n\in\mathbb Z^3\setminus0}
                     -\log(1-e^{-t|p_{\mathbf n}|}).
 \end{split}
\]
则对每个方向都是
\[
                D(t,\mathbf L)=t^{-1}e^{t C(\mathbf L)+S^0_{\mathbf L}(t)}.
                                                                    \tag{D15}
\]
验证时先取时间热核的零绕数。其余三维的非零绕数贡献 \(tC\)，所用积分为 \(\int_0^\infty e^{-A/(4u)}u^{-3}du=16/A^2\)。时间非零绕数配空间非零动量时，每个正绕数 \(k\) 给 \(e^{-kt|p_{\mathbf n}|}/k\)。剩下空间零动量的积分与 \(I\) 相减，代入 \(u=t^2v\) 后恰为
\(\frac12\int_0^\infty (e^{-t^2v}-e^{-v})\,dv/v=-\log t\)。
这里 \(-I\) 只固定一次，四个时间方向共用。若漏掉这个零动量的幂，后面的系数便不再是整数重数。

## 2　四个正实周期的一张表

采用 [RADIAL (D1)](RADIAL.md) 的 \(d=26,A,B,{\cal A},{\cal B}\)。置
\[
 q_i=l_i^2/U,\qquad \widetilde B(v)=e^{-\pi v}B(v)
           =1+\sum_{b\in{\cal B}}e^{-\pi v(1+b^2)}.
\]
固定单位后定义
\[
      \boxed{\quad Z(\mathbf l)=U^{-d/2} D(\mathbf l)^d
                       \prod_{i=1}^4 A(q_i),\qquad p=U^{-1}\log Z .\quad}
                                                                    \tag{D16}
\]
指定时间 \(t\) 时，保留 \(q_t=t/V\) 那一项。其余三项全部使用 (D1)，三个因子的幂相乘为 \((t^3V)^{d/2}\)，正好消去 \(U^{-d/2}t^{-d}\)。故
\[
 \begin{split}
 \log Z(t,\mathbf L)&=t B_0(\mathbf L)+S_{\mathbf L}(t),\\
 B_0(\mathbf L)&=d C(\mathbf L)+\pi V\sum_i L_i^{-2},\\
 S_{\mathbf L}(t)&=d S^0_{\mathbf L}(t)+\log A(t/V)
                      +\sum_{i=1}^3\log\widetilde B(tV/L_i^2).
 \end{split}                                                       \tag{D17}
\]
这一步没有按时间方向另乘任何因子。特别是首指数 \(B_0\) 已固定，\(e^{S_{\mathbf L}}\) 是把该首指数除去的普通热迹。

在给定横截面上，先取 \(d\) 份非零动量玻色振子，各振子占用数为任意非负整数。再从 \(\mathcal A\) 取一个指标，能量 \(\pi r^2/V\)。最后每一根 \(L_i\) 独立选真空或 \(\mathcal B\) 中一个指标，后者的能量 \(\pi (1+b^2)V/L_i^2\)。全部能量相加，重复指标按重数计。每一因子都恰有一个真空。正时热迹有限，任一有界能窗只有有限项。把 (D17) 指数化就得到这个谱的热迹乘首指数。核和空间平移可同时实现，见 [TRANSLATION §1](TRANSLATION.md)。高斯和在 \(\Re q>0\) 正规收敛，振子和与 \(C\) 也在每个正点的某一小复邻域正规收敛。因此表在正实长度上实解析。

## 3　任意长宽比的上端和真空归一

由两列的局部有限性、首级及 (D1)，有
\[
 \begin{array}{ll}
 \log A(q)=\pi/q-(d/2)\log q+O(e^{-\pi/q})
                               &(0<q\le1),\\
 \log A(q)=O(e^{-c q})         &(q\ge1),\\
 \log\widetilde B(v)=-(d/2)\log v-\pi v+O(e^{-c/v})
                               &(0<v\le1),\\
 \log\widetilde B(v)=O(e^{-\pi v}) &(v\ge1).
 \end{array}                                                       \tag{D18}
\]
常数允许依赖这两列，\(c>0\)。例如最后一项用 \(\sum_{b\in{\cal B}} e^{-\pi b^2}<\infty\)。这三个倒过来的因子高温时只付对数，而第 85 轮的 [SHARP (17)](../../2026-12-12/physical-cooling85/SHARP.md) 付倒数。这是能同时满足 (D12)、(D13) 的关键。

由 \(|p_{\mathbf n}|\ge 2\pi\sum |n_i|/(\sqrt3 L_i)\)，按正整数 \(k\) 展开对数，
\[
 S^0_{\mathbf L}(t)\le
 \sum_{k\ge1}\frac{\prod_i(1+C L_i/(kt))-1}{k}
 \le C'\left(\sum_i L_i/t+\sum_{i<j} L_i L_j/t^2+V/t^3\right).       \tag{D19}
\]
当 \(t,L_i\ge s,\ 0<s\le1\) 时，右端至多 \(C''V/s^3\)。还有
\[
 \log A(t/V)\le C V/t,\qquad
 \log^+\!\frac{L_i^2}{tV}
     \le \log(L_i/s)+2\log(1/s),\qquad L_i/s\le V/s^3 .
\]
因此 \(S_{\mathbf L}\le C V s^{-3}(1+\log(1/s))\)。热熵
\(H=S-tS'\le2S(t/2)\) 由凸性得到。再用
\(C(\mathbf L)/V\le C'(\min_i L_i)^{-4}\) 和 (D17) 即得 (D12) 的压强上端。

由普通迹的 \(\partial_t p=-H/(t^2V)\)，\(p\) 对每轴非增且非负，任意一组无穷端点存在。全无限时为零。确实 (D19) 除以 \(tV\) 后趋零，\(\log A/(tV)\le C/t^2\)，最后三个对数用 \(O(1+\log^+ (L_i^2/(tV)))\) 即可。故已作与 (D12) 同型的全无限压强减法。把表限制在任意格距的整倍数，按每根方向取一步正核，其幂和原表完全相同。这里只在核级别可以这么做，没有在这些格上定义共同的四维 Wilson 边作用。

## 4　低温、立方长圆和低能计数

先固定 \(t>0\)，令三根空间轴都趋于无穷，比例任意。(D18) 给 \(\log A(t/V)/V\to\pi/t\)，其余三个对数各为 \(o(V)\)。对 (D19) 的每个 \(k\) 用 Riemann 和，尾和用展开后的同一上端除以 \(V\)，得到
\[
  \lim\frac{S^0_{\mathbf L}(t)}{V}
  =\sum_{k\ge1}\frac{1}{k(2\pi)^3}\int_{\mathbb R^3} e^{-kt|p|}\,d^3p
  =\frac{\pi^2}{90t^3}.
\]
这证明 (D13)，而 \(t e_p(t)\downarrow\pi\)，保留了[第 85 轮单调性](../../2026-12-12/physical-cooling85/COOL.md)。热熵密度趋于 \(2\pi/t+4d\pi^2/(90t^3)\)，可用凸函数收敛且极限可微来取一阶导数。空间固定为 \(R^3\) 且 \(u=hR\)，对每个固定 \(h>0\) 有
\[
 S_{R^3}(hR)=\frac{\pi}{h}R^2+d\log R-\tfrac d2\log h
                  +d S^0_{(1,1,1)}(h)+O_h(e^{-c_hR^2}).
\]
故同立方三圆差 \(J_R(R/2)=2\pi R^2/3+O(1)\)，也保留了面积次数。最小正能最终等于 \(\pi r_1^2/R^3\)，\(r_1\) 是 \({\cal A}\) 中最小正数。

记按重数计的能量密度不超过 \(u>0\) 的态数为 \(N_{\mathbf L}(u)\)，则
\[
 \lim_{\min L_i\to\infty} V^{-1}\log N_{\mathbf L}(u)
   =\inf_{t>0}\{e_p(t)+tu\}
   =2\sqrt{\pi u}+O(u^{3/2})\quad(u\downarrow0).                  \tag{D20}
\]
上端来自热迹。取 \(0<w<u\)，选 \(t_w\) 使 \(-e'_p(t_w)=w\)。在该热律下，用两个邻近时长的指数矩，得到密度落在 \((w-\delta,w+\delta)\) 以外的概率趋零，任取 \(0<\delta<\min(w,u-w)\)。具体地，右尾的对数概率除体积上极限至多 \(e_p(t_w-h)-e_p(t_w)-h(w+\delta)<0\) 对充分小 \(h>0\) 成立，左尾同理。因此计数的对数密度下端是 \(e_p(t_w)+t_w(w-\delta)\)，送 \(\delta\downarrow0,w\uparrow u\)。最后一项展开用丢掉正的 \(t^{-3}\) 项作下端、代入 \(t=\sqrt{\pi/u}\) 作上端。因此额外的联合短时预算也不改善 [COOL (14)](../../2026-12-12/physical-cooling85/COOL.md) 的平方根次数。
