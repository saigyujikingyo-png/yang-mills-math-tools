# 一只固定方盒，实迹同码概率与有限谱尾

在 \(R^4\) 原历史对应的裸作用上，另取固定物理方盒 \((2t)^4\)，\(t>0\)，空间、时间的格数都取 \(L=2n\)，例如 \(n=\lfloor t d_N\rfloor\)。仅测相隔 \(n\) 的两张完整空间片的 Wilson 实迹码。连通群用 [SCALAR (52)](SCALAR.md)，一般群用 [HIERARCHY (67)](HIERARCHY.md) 的 \(s=L\)。令
\[
     W=\sum_h\sqrt{\Pr_{2n,L}\{H(X_0)=H(X_n)=h\}}\ge1 .
\]
在每一正常码字内，按此前证明，剩余至多 \(K\) 个小直径类，常数 \(K\) 与 \(L,t\) 无关。以下给出一个固定形状的充分判据，允许 \(K>1\) 和极限热谱有多重底能。此时只把 \(\log K\) 加在普通热谱熵里会丢失 \(W\downarrow1\) 的信息。

* 连通群可取 \(K=[\mathcal N:C(H)]|Z(H)|^3\)。还可另测三根周期闭路 \(g\) 在同一根处的全部 \(\ell(a_i^{-1}g)\)。由 [FRAME (47)](FRAME.md) 得相应群元误差至多 \(C_G n^{-25}\)，沿绕行的原逐边误差累积至多 \(C_G L n^{-25}\)。这迫使三个中心绕行乘子全为一，故此时可取 \(K=[\mathcal N:C(H)]\)。
* 一般群取单顶块，最终代表至多 \(m=|G/H|\)。由 [BRANCH (55)–(56)](BRANCH.md) 可取 \(K=[\mathcal N:C(H)]\,b_G^m\)，\(b_G\) 是 (44) 局部逆估计所选的固定有限覆盖数。代表的顺序由实迹的前缀确定。顶块只有一个，无外部连接。

## 1　只要 \(W-1\) 小，超出 \(K\) 的总谱权就小

令 \(R=T^n/Z_n\) 的概率谱按降序为 \(p_j\)。也可以在 [MAGNETIC](MAGNETIC.md) 的内积空间上用 \(R=A/Z_n\)，两者非零谱相同。对每个有码字概率 \(w_h=\operatorname{Tr}A_h/Z_n>0\) 的项，设 \(R_h=A_h/\operatorname{Tr}A_h\)。有
\[
 R=\sum_h w_h R_h,\quad
 \alpha=\|R\|_{\rm HS},\qquad \alpha_h=\|R_h\|_{\rm HS},\quad
               \sum_h w_h\alpha_h=\alpha W .
\]
对正常码字 \(h\) 选至多 \(K\) 个单位向量 \(\psi_x\)，各小直径类中取一个。用它们张成的空间投影 \(P_h\) 及 [MAGNETIC (14)](MAGNETIC.md) 得
\[
     \delta_n=\sum_h w_h(1-\operatorname{Tr}(P_h R_h))
               \le C_G(\beta V n^{-25}+n^{-30})=o(1).
\]
例外码字的投影可取零。这里每片 \(K\) 个长度有限的**代表向量**足够，不需要码字唯一确定整片。由 Cauchy，\(\sqrt K\alpha_h\ge\operatorname{Tr}(P_hR_h)\)，所以
\[
             \operatorname{Tr}R^2\ge(1-\delta_n)^2/(K W^2).        \tag{85}
\]

更强地，令 \(B=\sum_{j\le K}p_j\)。用 \(w_h\alpha_h/(\alpha W)\) 作概率权，记 \(\widehat R_h=R_h/\alpha_h,\ \widehat R=R/\alpha\)。则
\[
    E\|\widehat R_h-\widehat R\|_{\rm HS}^2=2(1-1/W),
     \qquad E\operatorname{Tr}(P_h\widehat R_h)
                  =\frac{1-\delta_n}{\alpha W}.
\]
因 \(\operatorname{Tr}(P_h\widehat R)\le B/\alpha\)，
\(\|P_h\|_{\rm HS}\le\sqrt K\)，有
\[
 \boxed{\quad
   \sum_{j>K}p_j
     \le 1-\frac{1-\delta_n}{W}+
                     \alpha\sqrt{2K(1-1/W)}
     \le \delta_n+ (W-1)+\sqrt{2K(W-1)} .
      \quad}                                                       \tag{86}
\]
这是对局部剩余向量方向随码字改变的控制。单有 (85) 不足以判别尾部是否很小。

## 2　对全部原支撑相的一个输入

在这个 \(t\) 上令
\[
      \eta=\liminf_R\liminf_N(W-1),\qquad
 H_0=\log K+2\log(1+\eta),\qquad
       d_0=(\eta+\sqrt{2K\eta})/K!.
\]
取实现下极限的同一批形状聚点。由 [第 85 轮正热谱紧性](../../2026-12-12/physical-thermal85/PRESSURE.md) 热概率列及纯度都收敛，故 \(H=-\log\sum p_j^2\le H_0\)。又 \(h=K+1\) 次独立取谱编号若全不同，则至少一项在前 \(K\) 名之外。用并集和 (86)，
\[
          e_h(p)=\Pr\{\text{全部不同}\}/h!\le d_0 .
\]
令 \(D=[z^h]\prod_{i=1}^h(1-z^i)^{-K}\)，按 [SMALL (70)](../../2026-12-12/physical-cooling85/SMALL.md) 取 \(C'_K\)，\(P_*=(4K+7)^3\)。按 [ONE (66)](../../2026-12-12/physical-cooling85/ONE.md) 和 [RANK (75)–(76)](../../2026-12-12/physical-cooling85/RANK.md)，有充分条件
\[
 \boxed{\qquad
 \theta=C'_K\,d_0^{1/P_*}\exp(hH_0P_*)/h!<1
     \quad\Longrightarrow\quad
                      \Delta_\xi\ge\frac{-\log\theta}{2Kt}.
 \qquad}                                                          \tag{87}
\]
在 \(K=1\) 时也可用下段的一阶方法。每个固定 \(K\) 都存在充分小的正门槛。该式取的是**同一只** \(2t\) 物理方盒的实迹读数，不需在不同时间长度分别计算第 \(2,\ldots,K+1\) 次谱矩。若 \(\eta=0\)，取任意正的放宽值再向零逼近。以上依赖所引第 85 轮的实形状扩张和原窗定理。没有证明实际的 \(\eta\) 达标。

对 \(K=1\)，若 \((1+\eta)^{-2}\ge0.93710\)，由 (85) 和[第 86 轮普通纯度判据](../physical-confinement86/FORMS.md) 所引的固定形状测试，即得 \(\Delta_\xi\ge4\cdot10^{-6}/t\)。例如基本 \(SU(2)\) 加三根周期闭路后 \(K=1\)。它的实代数是四元数，正交代数自同构固定单位且在虚部保持叉积，故是三维旋转，全部由单位四元数共轭实现。对一般连通群不能省去 \(\mathcal N/C(H)\) 的剩余轮换，例如某些表示中的复共轭保持全部实迹。

## 3　为何保留平方根

对抽象三维概率矩阵取两份同权的对角态，谱为 \((1-x,x,0)\) 与 \((1-x,0,x)\)，其中 \(0<x<1/2\)。各自秩二，平均的概率谱为 \((1-x,x/2,x/2)\)。依本页定义
\[
       W^2=\frac{(1-x)^2+x^2}{(1-x)^2+x^2/2}.
\]
所以 \(W-1\) 为 \(x^2\) 阶，但超出前二名的概率尾等于 \(x/2\)。仅凭有限秩及 (58) 的一般平均结构，(86) 右端的小量不能全部换成一阶。这是概率矩阵对照，没有把它解释成真实 Wilson 动力学。
