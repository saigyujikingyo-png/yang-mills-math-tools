# 同一半周角色的二项筛选与各行质量

2026-12-31。沿用 [#320 Sign §2](../physical-subarc320/Sign.md) 的实热时多项式。以下是热迹引理。用一次较高阈值的二项尾控制正号行在中心外的质量，也用它支付中心内的相对误差。各点最终共用一个固定的 Lipschitz 乘子。

## 1　条件与结论

令 \(Y\to\infty,\ h\ge0,\ a\to a_*>0\)。给定有限组点 \(t\)，各点有自己的计重实谱 \((\lambda_i,\sigma_i)\)，\(\sigma_i=\pm1\)。在同一点内，以下各热时用同一组谱和符号，省略 \(t\)。
\[
 D_y=\sum_i e^{y\lambda_i},\qquad D'_y=\sum_i\sigma_i e^{y\lambda_i}.
\]
撇号记插入。设各点一致满足
\[
 D_{1/2}\le e^{CY},\qquad |D_1-h|\le C e^{aY},\qquad
 |D'_y-h|\le e^{ayY+o(Y)}\qquad(3/4\le y\le1).                  \tag{1}
\]
末项的余量在所用热时上一致。每层只用下文一张有限热时表。记 \(s_i=\lambda_i/Y,\ w_i=e^{\lambda_i-aY}\)。

任取整数 \(d\ge1\) 满足 \(a_*d\ge64\)，置 \(b=1/(8d)\)。存在两个固定的 Lipschitz 函数 \(c_\sigma:\mathbb R\to[0,2]\)，对每个点有
\[
 \boxed{\quad e^{-aY}(D_1-h)=\sum_i w_i c_{\sigma_i}(s_i)+O(Y^{-1}),\qquad
 \sum_{\sigma_i=-1} w_i+\sum_{\sigma_i=+1,\ |s_i|\ge b} w_i=O(1).\quad} \tag{2}
\]
其中
\[
 c_\sigma(s)=1-\sigma \quad (|s|\le2b),\qquad
 c_\sigma(s)=1\quad (|s|\ge4/d),\qquad c_{+1}+c_{-1}=2.        \tag{3}
\]
故正号乘子在比删去区间更宽的区间上恒为零。可以预先增大 \(d\) 缩小这两个区间。各点间无需配根。若点集随层变化而 (1) 仍一致，结论与误差仍一致。

## 2　阈值共用的热时表

取 \(C\ge1,\ K>4(C+2)\)，整数 \(R>1+e^{dK}\)。令
\[
 L=\lceil Y\rceil,\qquad n=\lfloor Y/(8dR)\rfloor,\qquad
 B(z)=z\left(\frac{R-z}{R-1}\right)^{R-1},\qquad z_i=e^{-d\lambda_i/L}.
\]
只看 \(n\ge1\) 的晚层。在 \([0,R]\) 上 \(0\le B\le1\)，最大值在一。对任意 \(1/4\le u\le1\) 取
\[
 T_u(p)=\sum_{j=\lceil nu\rceil}^n {n\choose j}p^j(1-p)^{n-j},
 \qquad Q_u(z)=T_u(B(z))=\sum_k q_k z^k .
\]
则 \(Q_u(1)=1\)，只用 \(\lceil n/4\rceil\le k\le Rn\)，对应 \(y_k=1-kd/L\in[7/8,1]\)。以下所有线性恒等式和上界也适用于阈值的任意概率平均。读数仍是同一张有限表。

用绝对系数范数 \(\|Q\|_r=\sum_k|q_k|r^k\)。有
\[
 \|B\|_r=r\left(\frac{R+r}{R-1}\right)^{R-1}\le r e^{1+r}.
\]
取 \(r=e^{-adY/L}\)。晚层 \(a\ge a_*/2,\ Y/L\ge1/2\)，故 \(r\le e^{-16}<2^{-16}\)，\(v=\|B\|_r\le2^{-12}\)。由二项展开
\[
 \|Q_u\|_r\le 2^n v^{n/4}(1+v)^n\le2^{-n},\qquad
 \|Q_u\|_1\le(1+2 e^2)^n\le17^n.                              \tag{4}
\]
由于 \(n\asymp Y\) 且 \(\sum q_k=1\)，(1) 给
\[
 e^{-aY}\left|\sum_k q_k D'_{y_k}-h\right|
       \le e^{o(Y)}\|Q_u\|_r\le e^{-cY}.
\]
在 \(\lambda_i<-KY\) 上，每个 \(e^{y_k\lambda_i}\le e^{-KY/4}e^{\lambda_i/2}\)。于是
\[
 \sum_{\lambda_i<-KY}w_i(1+|Q_u(z_i)|)
    \le(1+17^n)e^{(C-K/4)Y}=O(e^{-Y})
\]
用到了 \(n\le Y/16\)。其余指标组成 \(A=\{i:s_i\ge-K\}\)，其上 \(0<z_i<R,\ p_i=B(z_i)\in[0,1]\)。逐根相减得
\[
 e^{-aY}(D_1-h)=\sum_{i\in A}w_i[1-\sigma_i T_u(p_i)]+O(e^{-cY}). \tag{5}
\]
求和项非负。标量 \(h\) 在热时组合中精确消去。

## 3　只先用一次高阈值

取 \(u_H=1023/1024\)。由 (5) 和 (1)，
\[
 \sum_{i\in A}w_i[1-\sigma_i T_{u_H}(p_i)]\le C+O(e^{-cY}).    \tag{6}
\]
负号行的方括号至少为一。正号行在 \(|s_i|\ge b\) 时有
\[
 |\log z_i|\ge1/16,\qquad
 z_i\le16/17\ \text{或}\ z_i\ge17/16,\qquad p_i\le578/579 .
\]
确实 \(B(z)\le ze^{1-z}\)，且对 \(z>0\)，积分给出
\[
 z-1-\log z\ \ge\ \frac{(z-1)^2}{2\max(1,z)}.
\]
右端在上述两段至少为 \(1/578\)，再用 \(e^{1/578}\ge1+1/578\)。若 \(X\sim{\rm Bin}(n,p)\)，Markov 界给 \(T_{u_H}(p)=\Pr(X/n\ge u_H)\le p/u_H\)。于是方括号至少为 \(1-(578/579)/u_H>0\)。加回深尾即得 (2) 的质量界。

还要控制允许质量无界的正号中心。若 \(|s_i|\le b\)，则 \(7/8\le z_i\le8/7\)，有 \(p_i\ge7/8\)。这里 \(z\le1\) 用 \(B(z)\ge z\)，\(1\le z\le8/7\) 用 Bernoulli 不等式 \(B(z)\ge z(2-z)\)。对所有 \(p\ge7/8\) 和 \(1/4\le u\le3/4\)，有相对界
\[
 1-T_u(p)\le (13/21)^{\lfloor n/16\rfloor}[1-T_{u_H}(p)].       \tag{7}
\]
令 \(m=\lfloor n/16\rfloor\)。对每个 \(j<3n/4\) 把 \(j\) 移到 \(j+m<13n/16<nu_H\)。每步 \(k\to k+1\) 的质量满足
\[
 \Pr(X=k)=\frac{k+1}{n-k}\frac{1-p}{p}\Pr(X=k+1)
        \le \frac{13}{21}\Pr(X=k+1).
\]
目标指标互异，求和即得 (7)，也包括 \(p=1\)。所以由 (6)，所有低阈值在正号中心的残余总权均为 \(O(e^{-cY})\)。整个论证没有将一致逼近误差乘上 \(h e^{-aY}\)。

## 4　非退化平均与固定乘子

定义
\[
 r_0(p)=\min(1,\max(0,2p-1/2)),\qquad
 F(p)=3r_0(p)^2-2r_0(p)^3.
\]
以分布函数 \(F\) 在 \([1/4,3/4]\) 上平均阈值。于是
\[
 \overline T(p)=\int T_u(p)\,dF(u)=\mathbb E F(X/n),\qquad
 |\overline T(p)-F(p)|\le12\,p(1-p)/n\le3/n.                   \tag{8}
\]
这里 \(F'\) 连续，\(\|F'\|_\infty\le3\)，分段二阶导模至多 24。一次 Taylor 项在期望下消去。若直接用均匀平均，分布函数换成 \(r_0\)，由 \(2\mathbb E|X/n-p|\le n^{-1/2}\) 得 (2) 的 \(O(Y^{-1/2})\) 版本。

最后只为定义极限乘子，把 \(B\) 在 \(z>R\) 延为零，记作 \(\widetilde B\)。置
\[
 P(s)=\widetilde B(e^{-ds}),\qquad c_\sigma(s)=1-\sigma F(P(s)).
\]
两段在 \(z=R\) 连续，且在 \(0\le z\le R\) 上 \(d\,z|B'(z)|\) 有界，故 \(P,c_\sigma\) 全局 Lipschitz。若 \(|s|\le2b\)，则 \(3/4\le e^{-ds}\le4/3\)，按 §3 有 \(P(s)\ge3/4\)。若 \(|s|\ge4/d\)，则 \(z=e^{-ds}\le e^{-4}\) 或 \(z\ge e^4\)，由 \(ze^{1-z}\) 得 \(P(s)\le1/4\)。这就给 (3)。

在 \(A\) 上半时迹给 \(-K\le s_i\le2C\)，故 \(p_i=P(s_iY/L)=P(s_i)+O(Y^{-1})\)。在 (5) 里使用平均后的乘子。正号中心 \(|s_i|<b\) 用 (7) 整段移去，固定乘子在此恒为零。其余各行用 (8)、Lipschitz 界及 (6) 所给的有界质量，总代价 \(O(Y^{-1})\)。深尾乘子有界，可按 §2 加回。证明了 (2)。这一步也证明了逐根替换的绝对误差总和为 \(O(Y^{-1})\)。

## 5　复算范围

在本目录运行

~~~sh
python3 -IB filtercheck.py
~~~

脚本用整数和有理数检验常数及两种平均。已通过 24,768 次二项计数平移、1,548 组二项分布、1,600 次多项式求值和 80 组带 \(10^{320}\) 个形式平台副本的有限迹恒等式。它不验证 (1) 的物理来源或无限谱极限。
