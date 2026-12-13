# 只看同一地点的三个时长

本页将[第 85 轮的连续形状结论](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/COOL.md)和本包有限表接合。连续形状使用的是该稿的纸面前提。若不想使用角度估计，可直接改用 [COVER](COVER.md) 的多尺度有限格路。

## 1　一个可消去的端点量

在 [GATE](GATE.md) 的同一真实热表上，
$$
  0\le J(s)\le\log\frac{\lambda_1}u=S(s)-S(2s),\qquad
  \lambda_1\le L=\max_i\sum_j w_j a_{ij},\qquad a_{ii}=1.       \tag{31}
$$
$S$ 为除过首根的对数迹。第一式来自 $\sum\lambda_i^3\le\lambda_1 u$。第二式对 $B$ 分块，对角用迹上端 $w_i$，非对角用 Hilbert–Schmidt 上端 $G_{ij}$，对块范数组成的向量作二次型。相应非负矩阵作用在 $(\sqrt{w_i})$ 上逐分量至多是 $L$ 倍原向量，得到算子上端。于是只要 $U>0$ 就有 $J(s)\le\log(L/U)$。与 (2) 取小。

当 $k$ 组等重，$d=k^{-1}\sum D_i$，若 $L_0=\max_i\sum_{j\ne i}a_{ij}$，则
$$
 J(s)\le \log(1+L_0)-\log(1-d).
$$
这里没有 $\log k$。因此即使标签数为体积的指数，只要在 [COVER (24)](COVER.md) 的全网格有这两笔对数成本之和的次体积幂上端，就够用。不要求某个指定的真空概率有多项式下端。但 $L_0$ 的实际增长取决于对所有相邻标签的辨识能力，仍须估。取 $a_{ij}=1$ 时原先的 $\log k$ 会回来。

## 2　凸性加一次单调给出的锐界

令 $e(s)\ge0$ 为任意凸函数，且 $s e(s)$ 非增。给 $r>1$，记
$$
 D_r(s)=e(s)+e(rs)-2e((1+r)s/2).
$$
那么
$$
 \boxed{\quad ((r-2)_+/r)^2 e(s)\le D_r(s)\le e(s).\quad}       \tag{32}
$$
对 $r\ge2$ 还有 $D_r(s)\ge(1-2/r)^2e(s)+(1-2/r)e(rs)$。确实，中点是 $rs/2$ 与 $rs$ 按 $(1-1/r,1/r)$ 的凸组合，用 $e(rs/2)\le2e(s)/r$。上端用 $e$ 非增。$1<r<2$ 时只用凸性。令 $s=1$，$c=\max(1,r/2)$，在 $x\le c$ 取 $e(x)=1/x$，往后取切线 $(2c-x)/c^2$ 的正部。它凸且 $x e(x)$ 非增，并在 (32) 取到左等。锐度只对这个标量类声称，不把例子当 Wilson 压强。特别是把末时长从 $3s$ 缩到 $2s$ 后，即使同样有一次单调，也会失去这一种直接下端。

当 $r=3$ 时有
$$
 \frac19 e(s)+\frac13 e(3s)\le D_3(s)\le e(s),\qquad
 \frac12 e(s)\le e(s)-e(2s)\le e(s),\qquad
 2e(s)-e(2s)\le14D_3(s).
$$
最后一步用 $2e(s)-e(2s)=[3e(s)-e(3s)+D_3(s)]/2$。切线例在最后一式取等。在这个标量类中，不需要额外估计整个冷端截距。

## 3　按原提取的物理限序

按[第 85 轮 PRESSURE (P3)、(P9)、(P10)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md)，每一内层形状聚点的 $e=e_P$ 满足上节假设。$e$ 的凸性也由同一形状表上的每体积对数迹在放开空间轴时取极限而得。若 $s\ge1,3s\le R$，同一内层聚点有
$$
 \left| R^{-3}J(s)-D_3(s)\right|\le 8C s/R^2 .
$$
因为三个时长在 (P9) 分别付 $1,4,3$ 份。对原方体长短差 $J_R(s)$，可用 $J_R(s)\le S_{R^3}(s)$，故
$$
 \boxed{\quad J_R(s)\le9J(s)+73 C s R.\quad}                      \tag{33}
$$
这是内层极限的估计。对原格只按固定 $R$ 的 $\limsup_N$ 理解整个差。分数步实际采样时使用同一格距对齐或先过极限。取固定 $s$，沿相同提取再扩盒，设 $d_*(s)=\liminf_R\liminf_N J(s)/R^3$，便有
$$
              j_*(s)/9\le d_*(s)\le j_*(s).
$$
其中 $j_*(s)$ 使用主控的长短差。故二者的指数判据完全相同。取 $s_R\sim C_0\log R$，若单个局部三圆差沿实际提取满足 $J(s_R)\le R^{\delta+o(1)},\delta<3$，按[第 83 轮低窗](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)给所有支撑相
$$
             \Delta_\xi\ge\min(3-\delta,2)/C_0 .
$$
要去掉这个 2 的截断，可以增加 [COVER](COVER.md) 的其它时长。两条方法对同一输入的要求不同。第 85 轮没有证明这里的实际 $\delta<3$。

## 4　怎样检验一阶幂能不能提高

设某张固定的第二层形状表上 $s e(s)$ 非增。如果只知此量有界，它完全可以趋向正数。三时差还给一个无需额外正则性的诊断。置 $\ell=\lim s e(s)$，则
$$
 \lim_{s\to\infty}3sD_3(s)=\ell,\qquad
      9sD_3(s)\ge s e(s).
$$
第一个等式逐项代入即可。特别沿一条无界时长子列证明 $sD_3(s)\to0$ 就消掉一阶主项。若 $D_3(s)\le C s^{-1-\nu}$ 在一条相邻比有界的递增序列上成立，$\nu>0$，则由 (32) 与单调性得全尾 $e(s)=O(s^{-1-\nu})$。固定表的每个时长先取空间无限极限再检验。不能随 $s$ 更换形状表来宣称同一个函数的渐近。若只求 [第 84 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96feca4698ab0d9e57f5c0ffef6a44db8cfaee83/research/physical-density84-2026-12-12) 的逐相下端，才可使用相应的下极限。

## 5　独立核查的范围

* [ANGLE (3)–(6)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md)中，先固定步长再取整幂。复横轴上的指数级数由实部控制，实底的阶乘衰减通过任意固定复紧集的正调和测度传递。倒根群离零后局部有限，可按局部解析多项式分支取角度最大值，不能直接给全部倒根共同解析编号。由垂直逼近积分后先送步长到零，才在实有序谱上得到同一个线性倍率。我在这些量词下没有发现缺项。
* COOL (7) 把负号的 $-a_*[g(r)-g(x)]$ 略去仍是上端。取 $x=r+\theta(X-r)$ 后先放开 $X$，每体积末项消失，给 $e(t)\le\theta e(\theta t)$。若固定 $x$ 直接放开 $X$，这一步得不到同一个结论。
* [RANK (71)–(76)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)中，$S(\theta R)=O(1)$ 才能把最初编号限到 $C/R$ 内且留下共同正质量。若只有 $o(R)$，保留两个计数的乘积。原低窗与反射行和界仍作为上游输入。外幂推谱时须保持首级一个编号和另外 $k$ 个不同编号，故费用为 $kgt$。当前核对未发现这一步量词错误。
* [INTEGER (27)–(31)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/INTEGER.md) 的尾质量上端用 $4/(1-1/\sqrt2)^2<48$，头部偏差平方用 $4(1+\sqrt2)^2<24$。零节点只给三次插值多项式，不能改成对无限维取零时迹。判据要求共同平台或另一个充分条件，单个有限格有离散谱并不够。
* 第 83 轮的局部换带、坏胞付费和逐相提取不是本包所证。验证有限尺度代数与有理模型不能替代这些上游证明。
