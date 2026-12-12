# 上游固定版及复核边界

在同一工作区读取各个已定版的独立 ZIP，逐项检查路径、包的 SHA-256 和解包内容，分别在独立目录运行各自的 replay-all.py。下表七个入口均返回零。它们是单独的上游资料，本包只含这次新增的证明和复算，不重复分发这些包。

| 轮次和固定版 | 项数 | ZIP SHA-256 |
|---|---:|---|
| [51 总荷窗](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f55a59201a4e9e024a5693fa5759331a2e135d5d/research/charge-window-2026-12-10) | 26 | 9a0f6c5768f3678230d070fda34c566c34ccf8ffe6232ae9e2e4efb65ab35826 |
| [52 双切口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12) | 62 | f98247c13d50449fdb958c95ad11b94bdc9173b088d971811cbc741a90d8badc |
| [53 阶数与计数](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2a8a0703b63d47fe25cf44fb37c721deb1033876/research/seam-order-2026-12-12) | 40 | d457b12e3499f3f0b852050e51ed4fb42227b73b3d8dc7038a21d0ce053fe09b |
| [54 热熵](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12) | 15 | 759ef38529b170f2153c3e48ea6db2199cdeca4a9cb80d7cd393b49b38003c9d |
| [55 有限作用](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/98679ecbd1bfa48b809fb74234b8441909c61ff2/research/shell-extension-2026-12-12) | 35 | f03c5c42928f70965b9b4c22ed349250f957edd30a901c818ddf3a2ff10f4ca0 |
| [56 中性增长](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/51806165e1fa13191eeccc6d5e74c64b3010fb9e/research/neutral-growth-2026-12-12) | 29 | 1cc3d31a8d7bec695f6c305295354113107250055906ca585111246f42611cea |
| [57 连续电步](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6baf3b86fb8d66e3e6d36563f5da24a3cf0a0833/research/coherent-tube-2026-12-12) | 51 | 76ad2aa83cda8a5a3985de6d90cad52186d5a3690f917d26673e6e56411e4ff9 |

另复算 [entropy-innovation](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12) 的本地 check.py，所核 MIXED.md 的 SHA-256 为 52c7af22a22dc5f8ae0cf60cad6fd1b3c208b678c9a9a22122b9897de212561e。角模推导与改进见 [ANGULAR](ANGULAR.md)。运行脚本不能替代对所有外部解析结论的证明。

## 归一、惯性和电荷计数

若 \(0\preceq B\preceq A,\ \|A-B\|\le\delta\|A\|\)，两者非零，令 \(a=\|A\|,b=\|B\|\)。有 \(A/a-B/b\preceq(A-B)/a\)，反向由 \(B/b-A/a\preceq(1-b/a)B/b\) 给出。分别按各自真空归一后的范数差至多 \(\delta\)，取 \(N\) 步可用逐因子差得 \(N\delta\)。保留块映回到同一空间以后才能这样比较。此界不控制热迹的体积重数。

记 \(E=3V\)，\(x=9\beta/8\)，\(L_n=\sqrt{x^2+(n+1)^2}-\sqrt{x^2+1}\)。每条边和每个顶点的三个中间荷都选 \(2d,2d+2,\ldots,4d\)，\(d=\lfloor\sqrt{x/8}\rfloor\)，三角相容，\(L_{4d}\le3/2\)。给出 \((d+1)^{2E}\) 个中性方向。上端在每个顶点对六个字符用 Hölder，\(\int|\chi_n|^6\le(n+1)^3\) 来自三对耦合。于是每边只付 \(n+1\)。以 \(\tau>0\) 倾斜并在每个 \(k=n+1\) 上拿 \([k,k+1]\) 积分，利用根式导数至多一，得到
\[
 \sum_{n\ge0}(n+1)e^{-\tau L_n}
 \le {(\sqrt{x^2+1}+1/\tau)\over1-e^{-\tau}} .
\]
乘 \(e^{\tau(3E/2+7)}\) 并将边和取 \(E\) 次幂，足以与下端共同确定 \(3V\log\beta+O(V)\)。

两档取奇边 1、偶边 2。模二循环维数 \(E-V+1-3=2V-2\)。任一顶点六边的任一偶局部选择都能实现，可由邻接基本面成对翻转非对向边生成，因而在 32 个偶子集上均匀。按奇度 \(0,2,4,6\) 的六价不变重数依次 \(15,9,6,5\)。令 \(B=(\log15+15\log9+15\log6+\log5)/32\)。对数 Jensen 给
\(2^{2V-2}e^{VB}\)。按第 56 轮 RANK 的非自由比例上端 \(1/1000\)，再取二维剪切等型，可留下
\[
 {999\cdot4\over 1000\cdot48V}2^{2V-2}
  \exp\{V(1000B-\log15)/999\}.
\]
[checks.py](checks.py) 用有理 atanh 级数包围两张表的二进对数。前者超过 311、1054，后者超过 301、1043。它们是截荷空间的秩，没有计入单位热权或真实近真空态数。

## 双切口、计数与两圆

第 52 轮 (S4) 上块为 \(4Q\)，以 \(A_j\) 接各正成本 \(B_j\)。等价于 \(\ker B_j\subseteq\ker A_j\) 及 \(\sum_j A_j B_j^\dagger A_j^*\preceq4Q\)。费为零又有非零响应会破坏整个正半定性。布局 \((-ja,R/2-4+ja)\) 各走 \(2/a\) 步后端片为 \((-2,R/2-2)\)。按整数嵌入，反射把 \(U\) 送至 \(\tau_{-4}\Theta U\)，将全配置平移四个物理单位得 \(Q_4\)。\(Q_0\) 的反射面另取。本包的正向梯度从内臂源出发，原 (S2) 对偶应用可从外端读回，取向不能混用。

对第 53 轮的多项式 \(p\)，可用标准圆对称复高斯 \(\zeta\)，\(E|\zeta_i|^2=1\)，按全纯延拓计算
\[
 E|p(w+\zeta/\sqrt\beta)-p(w)|^2
 =\sum_{\nu\ne0}\beta^{-|\nu|}|\partial^\nu p(w)|^2/\nu! .
\]
由不同多重次数正交得到。取 \(w=0,\ p(z)=\prod_{i=1}^k z_i\)，所得抽样平方的相对方差恰为 \(2^k-1\)。全阶估计不能直接证更小的截断成本也过线，亦无低方差结论。计数与低秩例外见 [TABLE](TABLE.md)。

在第 54 轮 (6)–(7)，令 \(\lambda=s/t,\ \nu=2s/(r-t)\)。从三因子 Hölder 的两个指数得到
\(-\lambda t(E_i+E_j)+\nu(r-t)E_i=-s(E_j-E_i)\)。热初端必须付 \(\sum c_{ij}e^{(r-t)E_i}\le Z(t)/Z(R)\)。若有限中心扭转群 \(\Gamma\) 与转移对易，且每个普通扭迹非负，傅里叶投影给 \(Z_0(t)\le Z(t)\le|\Gamma|Z_0(t)\)。同一真空归一，令 \(u_t=Z_0(t)/Z(t)\)，则
\[
 S_2(t)-S_{2,0}(t)=\log u_{2t}-2\log u_t
             \in[-\log|\Gamma|,2\log|\Gamma|].
\]
这只把亚线性熵的目标换到中性空间。短圆上的紫外渐近和第 56 轮的全保留秩尚未支付 \(t\sim C\log R\) 的真实上端。
