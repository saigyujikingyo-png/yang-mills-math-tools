# 五片换序的有限次条件试验

沿用[第 96 轮的普通长短圆与五端](../physical-sheet96/GENERATOR.md)。
一只 \(s\) 圆、一只独立 \(L=ms\) 圆，两端交换。取公平位 \(U\) 选择布局，
同时交换真端 \(E\) 和报告 \(C\)。记
\[
   r=\Pr(U=1\mid C),\quad t=\Pr(U=1\mid E,C),\quad
   z(p)=2\sqrt{p(1-p)},\quad h(p)=-p\log p-(1-p)\log(1-p).
\]
本页 \(h\) 是二元熵，\(z\) 是亲和度的后验读数。
本页先核对[分析侧 SWAP (W1)–(W5)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c08efe850cf5df22933fcb324a3ac000b31f617/research/thermal-tensor-2026-12-13/SWAP.md)
和同根取票，再给出平方根亲和度的有界实现及整数次风险界。
条件试验始终要求原真样本，不把从任意同报告场出发的若干步当成真根。

## 1　收费选在最末步

若两种布局用一份解码器 \(D(E\mid C)\)，对真实联合律的平均条件 KL 费用至多
\(\delta\)，则
\[
 E[h(r)-h(t)]=I(U:E\mid C)\le\delta,\qquad
 K_s^{-1}\ge A_d\ge E z(t) .
\]
第一项是按公平后验拆分两种布局的 KL 风险，剩项为混合后验对该核的风险。
第二项由忘掉报告时亲和度只增。
取 \(\lambda\ge1/\log2\)，令 \(u\in(0,1]\) 由
\(\lambda=u/\log(1+u^2)\) 给出，置 \(a=u^2/(1+u^2)\)，
\(F=z-\lambda h,\ x=\min(p,1-p)\)。
定义
\[
 g_\lambda(p)=\lambda h(p)+
      \begin{cases}x F(a)/a & x<a,\\ F(x)&x\ge a.\end{cases}
\]
则
\[
                     A_d\ge E g_\lambda(r)-\lambda\delta .         \tag{19}
\]
确实 \(xF'(x)-F(x)=-v+\lambda\log(1+v^2)\)，
\(v=\sqrt{x/(1-x)}\)。由 \(\log(1+y)<2y/(1+y)\) 于 \(0<y\le1\)，
\(v/\log(1+v^2)\) 严格下降，故 \(F(x)/x\) 在 \(a\) 取最小。
在中央段 \(F''=(\lambda-1/z)/(x(1-x))\ge0\)，且两端割线与它相切。
这给出 \(F\) 的下凸包。加回 \(\lambda h\) 后全局凹且对称。
给报告时先对下凸包应用 Jensen，再用熵差上端即可。
\(\lambda=1/\log2\) 时 \(g_\lambda=h/\log2\)，在报告无信息、端点以固定概率
完全揭开布局的实验中取等。若只给报告分数 \(E z(r)\)，
不能直接把 \(\delta\) 乘常数线性扣除。
[共同解码的原假设](../physical-sheet96/MIXED.md)下可取 \(\delta=5D_j\)；
五个位置须共同对齐且弧不交，热长只进入远外部，铺块时不改本地插入，
保留已读的同层胞。在不动的三片直接读取真值时仅解码两片，
仍须在那三张真片的同一联合律上计算。若报告为真五端，则 \(\delta=0\)。

## 2　固定样本数，只读末标签

取一个保持给 \(C\) 后整组条件律的核，可以同时改变内部场和布局。
从原根 \(\omega\) 出发，以彼此独立的新随机数运行同一核 \(l\) 次，每次重置到 \(\omega\)。
记末标签为 \(B_i\)，\(p=p(\omega)\) 为给该根的正票概率。
则 \(E[p\mid C]=r\)。令 \(\bar B_l=l^{-1}\sum B_i\)，得到
\[
 K_s^{-1}\ge A_d\ge
      E g_\lambda(r)-\lambda\delta\ge
      E g_\lambda(p)-\lambda\delta\ge
      E g_\lambda(\bar B_l)-\lambda\delta .                        \tag{20}
\]
每根的分数在零至一之间。右端随 \(l\) 单调增加，逐一删一票的平均等于全部均值。
不假设核在有限步内混合。\(E g_\lambda(r)-E g_\lambda(p)\) 可以很大。
恒等核的所有票都相同，下端就为零（另有解码扣项）。
只使用频率 \(p\) 的实验，令 \(g=z\) 且 \(\delta=0\) 时另有
\[
 0\le z(p)-E[z(\bar B_l)\mid\omega]\le 2/\sqrt l .
\]
取二元概率的平方根向量。两单位向量的坐标交换二次型差至多二倍距离，
而平方根距离平方至多 Pearson 散度，其条件均值为 \(1/l\)。
熵版本有
\(0\le h(p)-E[h(\bar B_l)\mid\omega]=E {\rm KL}(\bar B_l\Vert p)\le1/l\)。
由 \(g_\lambda-\lambda h\) 凸，
\(0\le g_\lambda(p)-E[g_\lambda(\bar B_l)\mid\omega]\le\lambda/l\)。
端点 \(p=0,1\) 单独取零误差。

## 3　少量分支的有界解析读数

令 \(q=1-p\)，\(K\) 表示首票后连续异票个数，直至遇见首个同票。
则 \(\Pr(K\ge n\mid\omega)=p q^n+q p^n\)。
完整试验含首票及终止票，\(0<p<1\) 时平均三票，端点时两票。
取 \(l\ge1\)，记
\[
 H_l=\sum_{n=1}^{\min(K,l)}{1\over n},\quad
 Z_l={4\over\pi}\sum_{n=1}^{\min(K,l)}
                      {4^{n-1}[(n-1)!]^2\over(2n-1)!}.
\]
两种读数分别给 \(h(p),z(p)\) 的下端。条件期望随 \(l\) 增至真值，
且有
\[
     h(p)-E H_l\le {1\over l+1},\qquad
     z(p)-E Z_l\le {4\over\pi\sqrt{l+1}} .                          \tag{21}
\]
本节公式中的期望给定 \(\omega\)。第一式逐项用对数级数，
尾部用 \(\sum_{n>l}(p q^n+q p^n)\le1\)。
第二式的系数 \(a_j=4^j(j!)^2/(2j+1)!=\int_0^1[4x(1-x)]^jdx\)。
完整期望等于
\[
 {4pq\over\pi}\int_0^1\left({1\over1-4q x(1-x)}
                         +{1\over1-4p x(1-x)}\right)dx=2\sqrt{pq},
\]
因两个反正切的和为 \(\pi/2\)。又 \(a_j\le1/\sqrt{j+1}\)
由比值归纳。完整 \(Z\) 的平方至多 \(64K/\pi^2\)，故二矩至多 \(64/\pi^2\)。
\(H_l/\log2\) 和 \(Z_l\) 在每个固定截止都有确定上端，可能大于一。

**只需一个有界位的替代法。** 先抽两张新票看是否相异，其成功概率 \(a=2pq\)。
每次失败后，若已试 \(n\) 次，再以 \((2n-1)/(2n)\) 的概率继续，成功即停。
最多尝试 \(l\) 对，成功记一。读数乘 \(\sqrt2\)，条件期望为
\[
    \sqrt2\,a\sum_{j=0}^{l-1} c_j(1-a)^j,\qquad
     c_j={\binom{2j}{j}\over 4^j}.
\]
由二项式级数它递增到 \(z(p)\)，尾至多 \(\sqrt2\,c_l\)。
最坏平均尝试不超过 \(\sum_{j<l} c_j=2l c_l\)。
这是[第 63 轮配对平方根](../../2026-12-12/count-sewing/PAIRED.md)的单层用法。
真实 \(\delta>0\) 时对这个读数可扣分析侧 (W6) 的 \(\sqrt{\delta/\log2}\)，
若要线性误差用 (20) 或 \(H_l/\log2\)。
这些都是总体下端，固定根、有限截止、训练后选核的统计费用仍须各自处理。

## 4　反向小核验收

若固定一种 \(\lambda,l\)、核与布局，设 \(Z_i\in[0,1]\)
为第 \(i\) 个独立真根的 (20) 分数，目标 \(a_*=m^{-7/4}+\lambda\delta<1\)。
在 \(A_d\le m^{-7/4}\) 下，对任意按此前记录选的 \(0\le\eta_i\le1/a_*\)，
\[
                  \prod_{i\le n}(1+\eta_i(Z_i-a_*))
\]
为初值一的非负超鞅。达到 \(1/\alpha\) 即停的错误概率至多 \(\alpha\)，
由停时截断及 Markov 不等式。若改用每步预定的不同收费，
仍要在上一个真根之后、下一根之前决定并逐项用相应的 \(a_*\)。
完整核保持条件律及真实起点都不可免，统计通过也不替代细化与扩盒证明。
