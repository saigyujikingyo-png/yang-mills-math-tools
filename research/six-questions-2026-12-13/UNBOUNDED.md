# 当秩随体积增加，怎样补一笔可核的费用

本页处理 [SIGNED](SIGNED.md) 的有符号试词。它不要求共同标签或正核分组。保留同一物理空间、两个完整对径片和真实归一。令 $B=CC^*$，$C=\sqrt p$ 是逐元根，$\lambda_i$ 是 $B$ 的有序概率，$u=\sum\lambda_i^2,\ \mathcal E=\sum\lambda_i^3/u^2-1$。只在普通转移的上述配置中，$\log(1+\mathcal E)$ 具有三圆差解释。

## 1　精确的增长秩补充条件

给秩 $k$ 的平坦试词 $M$，公平损失 $b(M)$ 见 [SIGNED (10)](SIGNED.md)。取 $0<z\le 1-2b(M)$，若 $M\ge0$ 可取 $0<z\le1-b(M)$。令 $a=2(1-z)$。对每个 $R>1$ 有
$$
 \mathcal T_R(k)=k^2\sum_{\lambda_i>R/k}\lambda_i^3,\qquad
 \boxed{\quad \mathcal E\le
         \frac{a R(1+\sqrt R)^2+\mathcal T_R(k)}{z^8}.\quad}       \tag{F8}
$$
设 $r_i=\sqrt{k\lambda_i}$，$e_i=1_{i\le k}$。由奇异值迹不等式，
$\sum_i(r_i-e_i)^2/k\le a$，$ku\ge z^4$。将按 $\lambda_i$ 抽样的方差中心改用 $1/k$，分子变为
$\sum_i r_i^2(r_i^2-1)^2/k$，分母 $(ku)^2$。小根按 $r_i^2\le R$，首 $k$ 项因式分解，尾项直接用 $(1-r_i^2)^2\le R(1+\sqrt R)^2$。超阈值的项直接用 $r_i^6$。

对任意增长的谱表，包括秩有界或无界两种情形，以下两件事等价。

1. $\mathcal E\to0$。
2. 允许 $k$ 随表变化，有平坦试词 $b(M)\to0$，且对一个固定 $R>1$ 有 $\mathcal T_R(k)\to0$。

第二项到第一项由 (F8)。反向用 [SIGNED (13)](SIGNED.md) 取 $k$，由同一标量式
$|\sqrt{ku}-1|^2\le16\mathcal E/9$。给定 $R>1$，充分晚时 $ku<R$，于是
$$
          \mathcal T_R(k)\le
          \frac{(ku)^2}{(1-ku/R)^2}\mathcal E.
$$
所以任意固定 $R>1$ 均可。这里把高根的费用写出来，避免在高秩下把无权的均方逼近当成三次矩逼近。

## 2　只需同一圆的有限标签

任取两张片的有限分割 $A_i,B_j$，令 $L_{ij}=\sqrt{\Pr_p(A_i,B_j)}$。两端可分别加独立噪声后再分组。对整数 $h\ge3$，
$$
 k^{h-1}\sum_i\lambda_i^h\le
           M_h:=k^{h-1}\operatorname{Tr}(LL^*)^h,
 \qquad \mathcal T_R(k)\le M_h/R^{h-3}.                          \tag{F9}
$$
将 $\operatorname{Tr}(CC^*)^h$ 按分割展开，对每个环上的 $2h$ 个块分别取 Hilbert–Schmidt 范数。各块范数就是 $L_{ij}$，各项乘积的和给右侧。该上端逐个概率非减，故可使用同一工作事件下的概率上端。这里不需要把粗表的每个单独特征值认作上端。粗标签数太少时，代价会大。

还有无须选择截点的形式。令 $h>3$ 为整数、$\theta=(h-3)/(h-1)$，
$$
             \mathcal E\le
       [a+4a^\theta(1+M_h)^{1-\theta}]/z^8.                       \tag{F10}
$$
先在 $i>k,r_i<1$ 上收 $a$。其它项令 $s_i=\max(r_i,e_i)$，有
$r_i^2(r_i^2-1)^2\le4(r_i-e_i)^2s_i^4
 \le4[(r_i-e_i)^2]^\theta(s_i^{2h})^{1-\theta}$。
用 Hölder 和 $\sum s_i^{2h}/k\le1+M_h$。若 $M_4$ 有界且公平损失很小，这给三次根阶的上端，适用于任意变化的秩。第 4 矩的作用和不能指望的一次方见 [REDTEAM §1](REDTEAM.md)。

**使用次序。** 每张实际短圆先选 $M$，以带符号两票试验得 $b$ 上端，以同一端片的有限表给 $M_h$ 上端，或只用 $\lambda_1\le R/k$ 令 (F8) 高尾为零。在 [COVER](COVER.md) 各长度分别按此法计费，可以令秩随长度、空间及格距变化。单个长度要走 [PRESSURE](PRESSURE.md) 则须保留连续形状的前提。若另需正的共同标签，按 [OVERLAP](OVERLAP.md) 单独查 $\chi$。试词、分割和支持相的选择不可在同一含噪区间中省去搜索费用。

**边界。** 高根判据的等价性无条件限于谱表。它没有证明任何一个大物理格盒能付清 (F8) 或 (F9)。[rank.py](rank.py) 读取完整联合概率的上端以及公平损失上端。$R$ 是无量纲谱截点，与外层物理周期符号无关。
