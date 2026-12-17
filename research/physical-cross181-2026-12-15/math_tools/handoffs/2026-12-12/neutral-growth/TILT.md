# 所有紧连通半单群的有限荷截断和保留维数

保持[单边稿](CASIMIR.md)的内积、原 Wilson 归一和忠实表示。令 \(G\) 为正维紧连通半单群，\(d=\dim G\)。用三维立方周期空间，偶数 \(L\ge4,\ V=L^3,\ E=3V\)。在[空间类型稿](MARKER.md)的 \(B=DD^*\) 表象中，给每根自旋网络边赋成本
\[
       q_\lambda=\min(C_\lambda/\beta,\sqrt{C_\lambda}),\qquad
       P={\bf1}_{\{\sum_e q_{\lambda_e}\le C_* E+u\}},
                \qquad u\ge0,\ \beta\ge1 .
\]
常数只依赖 \(G\) 和原表示，\(C_*\) 取充分大。令 \(A=D^*D,\ A_P=D^*PD,\ \lambda_0=\|A\|\)。

1. 有 \(c>0\)，使
\[
 \|A-A_P\|\le e^{-E-cu}\lambda_0,\qquad
 0\le\operatorname{Tr}[(A-A_P)A^{n-1}]
          \le e^{-E-cu}\operatorname{Tr} A^n,\quad n\ge1 .             \tag{1}
\]
2. 对 \(0\le u\le E\) 及任意空间类型 \(\tau\)，中性等型规范投影 \(\Pi_\tau\) 满足
\[
          \log\operatorname{rank}(\Pi_\tau P)
                     =d V\log\beta+O_G(V)\qquad(\beta\to\infty).     \tag{2}
\]
中性指三个空间中心通量平凡。上界允许不投中心与空间类型，须保留局部 Gauss 投影。全程可用非单连通群自己的表示格。基本表示 \(SU(2)\) 另有[具体门槛和两盒整数](RANK.md)。

## 1　两次电耦合的逐荷比较

记 \(r=\sqrt{C_\lambda},\ k\) 如单边稿 (3)。取一个与 \(\beta,L\) 无关的充分大数 \(s>1\)，则
\[
       z_\beta c_\lambda(\beta)
              \le C e^{-c q_\lambda} z_{s\beta}c_\lambda(s\beta).    \tag{3}
\]
为证此式，若 \(r\ge 2ks\beta/\log s\)，未归一特征标展开中每一项的比至多
\(e^{(s-1)\beta}s^{-\ell_\lambda}\le e^{-(\log s)r/(2k)}\)。
若 \(0<y=r/\beta\le 2ks/\log s\)，
\[
 \frac{\log(1+y/s)}{\log(1+y)}
 \le\frac{y}{s\log(1+y)}
 \le\frac{2k}{\log s\,\log(1+2ks/\log s)}\longrightarrow0 .
\]
故在单边稿 (1) 中取分子上界和分母下界，正指数损失至多负指数的一半。再用
\(r\log(1+r/\beta)\ge(\log2)\,q_\lambda\)
及 \(z_\beta/z_{s\beta}\le C_s\)。平凡型同样成立。这一步也适用于紧连通矩阵群的环面部分。

将 (3) 乘遍 \(E\) 条边，只在 \(I-P\) 上用总价。选 \(C_*\) 使 \(C^E e^{-cC_* E}\le e^{-E}\)，得
\[
      0\preceq A-A_P\preceq e^{-E-cu} A_s .
\]
\(A_s\) 仅将电面裸耦合改为 \(s\beta\)，所有归一分母、磁权和规范平均保持原样。它的配置核非负且逐点不超过 \(A\) 的核。取绝对值和正核迹即得 (1)，细节同[全紧群截断](../charge-pressure56/README.md)式 (5)–(8)。整个论证不要求 \(A_s\preceq A\)。

## 2　六价不变张量上界

令 \(l\) 为秩，\(m\) 为正根数，\(d=l+2m\)。先证
\[
       \int_G|\chi_\lambda|^6\le C (1+r)^{\,4m-l}.                  \tag{4}
\]
在极大环面以 \(u\) 表坐标，\(t_\alpha=|1-e^{i\alpha(u)}|\)，\(N=1+r\)。Weyl 公式给
\[
          |\chi_\lambda(e^{iu})|
                  \le C\prod_{\alpha>0}(N^{-1}+t_\alpha)^{-1}.     \tag{5}
\]
为免在多重根墙交点丢幂，说明局部除法。以当前点为心，用变量 \(y=N(u'-u)\) 在李代数中展开 Weyl 分子。它是有限个指数的和，最高权长度不超过 \(r\)，故在每个固定球上任意固定阶导数一致有界。每条 \(t_\alpha\le1/N\) 的根选离当前点最近的仿射墙 \(\alpha(u')=2\pi j\)，在 \(y\) 中离零至多常数。分子在每张选定的墙上恒零，可逐一除以单位法向的有符号距离。每次除法等于沿法向线段平均一阶导数，在固定球上由稍大固定球内的导数控制。不同正根给不同墙，先前相除后由稠密及连续性仍在其余墙上为零。故直到最后，商在零点一致有界。分子在零点的上界可乘入每个小因子 \(C N t_\alpha\)，与 Weyl 分母相除即得 (5)。在墙上取连续极限即可。

乘入 Weyl 密度 \(\mathrm{const}\prod t_\alpha^2\) 后，六次积分至多为
\[
                 C\int\prod_{\alpha>0}(N^{-1}+t_\alpha)^{-4}.
\]
非单根用 \(N^4\)，每条单根积分 \(O(N^3)\)。因群半单，单根诱导从极大环面到 \(l\) 维标准环面的满同态，Haar 概率被推成乘积 Haar。于是有 (4)。上述 Weyl 分子公式可在单连通覆盖群上使用，积分不改变。

在每个顶点以六次 Hölder 估计六个端点字符或共轭字符的积分。遍乘后，固定边标号表的规范不变维数至多
\[
                 C^E\prod_e(1+r_e)^\sigma,\qquad
             \sigma=(4m-l)/3,\qquad l+\sigma=2d/3 .                 \tag{6}
\]
固定 \(a>0\) 下，最高权格中 \(\sqrt{C_\lambda}\le x\) 的点数为 \(O((1+x)^l)\)。因此
\[
     \sum_\lambda(1+r_\lambda)^\sigma e^{-a q_\lambda}
               \le C_a\,(\sqrt\beta)^{l+\sigma}=C_a\,\beta^{d/3}.   \tag{7}
\]
例如在 \(r\le\sqrt\beta\) 直接计数，之后按 \(2^j\sqrt\beta\) 分壳，费用至少 \(2^j\)。结合 (6)、(7) 和指数倾斜，得 (2) 上端。上界常数允许 \(C_*\) 任意固定。

## 3　中性表和自由轨道给出下端

在原片的 Haar 空间中先不放磁权。以 \(P_{\rm G},P_{000}\) 表示规范平均和规范不变空间上的三向中心平均。由配置核正性，
\[
 \operatorname{Tr}(P_{000}P_{\rm G}K)
     \ge |Z(G)|^{-3}\operatorname{Tr}(P_{\rm G}K)
     \ge C^{-E}\beta^{d(E-V)/2}= C^{-E}\beta^{dV}.                  \tag{8}
\]
事实上保留中心平均的恒等项，限制全部顶点的规范变化在单位元 \(c/\sqrt\beta\) 球内，测度代价至多每点 \(C\beta^{d/2}\) 倍。原链接无需限制，双不变度量使其与变换后距离一致为 \(O(\beta^{-1/2})\)。故每个归一电核至少 \(c'\beta^{d/2}\)。

单边稿 (1) 给 \(c_\lambda(\beta)\le C e^{-a q_\lambda}\)。以一半指数扣掉 \(I-P\) 的总价，再以 (6)、(7) 求和，失去的迹至多
\[
                         C_1^E e^{-aC_*E/2}\beta^{dV}.
\]
预先增大 \(C_*\) 即令其小于 (8) 下端的四分之一。

还要删掉有非平凡空间稳定子的整表。每个非单位元固定的无向边数至多 \(V\)，见[空间计数](RANK.md)第 3 节，故总边轨道数 \(J\le2V\)。每个轨道给定一条边的表示后，其余标号由相同或对偶强制，某些选择还会被禁止。一个长度 \(k\) 的轨道的上界因子为
\[
 \sum_\lambda(1+r_\lambda)^{k\sigma}e^{-akq_\lambda}
                 \le C^k(\sqrt\beta)^{k\sigma+l}.
\]
这由一次 (7) 和 \(k-1\) 次上确界得出。故所有非自由表的迹合计至多
\[
            48V\, C_2^E(\sqrt\beta)^{\sigma E+2lV}
                   =48V\, C_2^E\beta^{dV-lV/2}.
\]
对充分大的 \(\beta\)，一致小于 (8) 的四分之一。留下部分的维数至少等于其迹，因为 \(K\) 是正收缩。每条中性自由轨道贡献若干份空间正则表示，投到 \(\tau\) 恰留下 \((\dim\tau)^2/(48V)\) 的比例。取对数得 (2)。

(8) 只用于电动能的计数。下篇以原热圈和完整磁权核对这些有限空间内实际有多少态落进指定能段。
