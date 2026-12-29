# 即使正时都有真核，两片总变差也可小到接近 \(R^{-1}\)

本文构造每盒一条连续时间、有限状态的可逆 Markov 半群。
每个正时条目严格正，谱为正，可在固定 \(R\) 后任意细化。
用 \(p_t\) 表示相距物理长度 \(t\) 的两片律。取任意 \(C>0\)，
\(\ell=C\log R+O(1),\ \delta=1\)。令 \(T_f,T_n\) 分别为
[远、近读数](../physical-order95/SQUARE.md)。
以下族满足
\[
 \log \operatorname{Tr}K_{R/2}=O(R^2),\qquad
 \operatorname{TV}(p_\ell,p_{\ell+1})=O((\log R)^2/R),\qquad
 \liminf_R T_f>0,\quad\liminf_R T_n>0 .                            \tag{L1}
\]
所有量给定起始片后也有相同的比较，热迹除外。因而对任意固定
\(\varepsilon>0\)，即使知道 \(R^{1-\varepsilon}\operatorname{TV}\to0\)，
仍不能只靠原时间核的正性、热迹面积界及半群结构推出 \(T_f\to0\)。
[另一例](SHARP.md) 在一列趋细的格上把上端降到 \(O(1/R)\)。

## 1　层级平均

让整数 \(\ell\to\infty\)，取 \(R\) 为最接近 \(e^{\ell/C}\) 的正 \(4\ell\) 倍数。
写
\[
       n=R/\ell,\qquad M=2^n,\qquad c=\log 2/\ell .
\]
先在 \(\{1,\ldots,M\}^n\) 上取计数测度。\(P_j\) 将前 \(j\) 个坐标
重新均匀抽样，保留其余坐标，\(0\le j\le n\)。
有 \(P_iP_j=P_{\max(i,j)}\)。取
\[
 \begin{split}
 S_j&=e^{-c(n-j)},\quad S_{-1}=0,\\
 H_t&=P_n+\sum_{j=0}^{n-1}S_j^t(P_j-P_{j+1})
      =\sum_{j=0}^n(S_j^t-S_{j-1}^t)P_j,\quad t>0 .
 \end{split}
\]
前式为正谱，后式为概率混合，\(P_n\) 的系数严格正。\(H_0=I\)。
由于 \(M=e^{cR}\) 及 \(\operatorname{Tr}P_j=M^{n-j}\)，
\[
 Z=\operatorname{Tr}H_R=1+n(1-M^{-1}),\qquad
 \operatorname{Tr}H_{R/2}=1+(1-M^{-1})\sum_{k=1}^n M^{k/2}.
\]
最终取 \(K_t=H_t^{\otimes\ell^2}\)，故其半圆对数迹为
\(O(\ell^2 n\log M)=O(R^2)\)。

## 2　同一对片的边缘

以下先算一份。固定始点 \(z\)，以 \(j(x)\) 记 \(x\) 与 \(z\)
不同的最大坐标号，\(x=z\) 时为零。第 \(j\ge1\) 层有
\(N_j=(1-M^{-1})M^j\) 个点。写
\(a=e^{-ct},\ b=e^{-c(R-t)}\)，有 \(ab=M^{-1}\)。
直接求和给第 \(j\) 层核值及相应条件概率
\[
 \begin{split}
 h_t(j)&=M^{-j} a^{n-j}(1-a)\frac{1-b^{n-j+1}}{1-b},\\
 \pi_t(j)&=N_j h_t(j)h_{R-t}(j)/(Z/M^n)\\
         &=\frac{1-M^{-1}}{Z}(1-a^{n-j+1})(1-b^{n-j+1}),\quad j\ge1.
 \end{split}                                                       \tag{L2}
\]
层零用剩余质量；给层后均匀，起点也均匀。
在 \(t\in[\ell,\ell+1]\)，\(a\le1/2,\ b\le 1/2\) 对大盒成立。
对 \(k=n-j+1\) 的两因子求导，绝对值上控为 \(c k(a^k+b^k)\)。
正层的绝对差和至多 \(O(c/n)\)，零层绝对差不超过该和。
把 \(\ell^2\) 份独立张量用逐份替换比较，总变差至多
\(O(\ell^2 c/n)=O(\ell^2/R)\)。

## 3　真换序仍能辨认

在单份远片原票中读 \(x=X_\ell,\ y=X_{R-\ell-1}\)，令
\(m=R-2\ell-1,\ a=e^{-c\ell}=1/2,\ a'=e^{-c(\ell+1)}\)。
两点分处 \(j=k-1,k\) 层时，两者的最大差异坐标是 \(k\)。
记这件事的两种有序概率为 \(F_{k-1,k},F_{k,k-1}\)，则
\[
 F_{k-1,k}=\frac{M^n}Z N_{k-1} N_k h_\ell(k-1)h_{\ell+1}(k)h_m(k).
\]
交换后将两个短时的层号互换。对 \(2\le k\le n\)，由 (L2)
有共同的绝对常数下端 \(F_{k-1,k}\ge c_0/n\)。
具体地，将
\(h_t(j)=M^{-j}e^{-ct(n-j)}(1-e^{-ct})\sum_{i=0}^{n-j}e^{-c(R-t)i}\)
中三个和都只留第零项，余下即
\((1-M^{-1})^2 a(1-a)(1-a')(1-e^{-cm})/Z\)。
又
\[
 \frac{F_{k,k-1}}{F_{k-1,k}}
         =\frac{a'}a\,[1+O(M^{-1})]=e^{-c}[1+O(M^{-1})] .          \tag{L3}
\]
这里误差只含两个短时对应的几何和，均为 \(1+O(M^{-1})\)。
故充分大时 \(1-\sqrt{F_{k,k-1}/F_{k-1,k}}\ge c_1/\ell\)。

单份真实两票的亲和度记为 \(A\)。只看层号会提高亲和度，
把两票平方根差的平方除二后，保留上述相邻层及反向事件，得到
\[
   1-A\ge\sum_{k=2}^n
       (\sqrt{F_{k-1,k}}-\sqrt{F_{k,k-1}})^2\ge c_2/\ell^2.
\]
整份试验只投一个共同的排序位，两票亲和度为 \(A^{\ell^2}\)。
于是 \(T_f\ge1-A^{\ell^2}\ge1-e^{-c_2}\)。
[近远比较](../physical-order95/SQUARE.md) 又给 \(T_n\ge T_f/4\)。
这证明 (L1)。

该半群随空间盒改变。它没有四轴局部作用、原粗化核或 [LOCAL](../physical-poweraudit94/LOCAL.md)
中的空间二阶差分输入。本例阻止的是从两片总变差到换序后验的一般估计，
并未在 Wilson 族上否定任何质量隙命题。
