# 局域词与带电首态的路径读数

本页给出一条适用于任意有限盒的估计。输入是同一真实正转移的平凡扇区隙和带电首能，不需井、半经典展开或转移维数。它把带电扇区与真空在有限时间内的读数之差控制到带电分裂的一次幂，至多多一个对数。最后再与 [ENERGY](ENERGY.md) 组合。

## 1　真空表和中心相位

令 \(K\) 为真空变换后的物理转移，\(\nu(dX)=\psi_0^2 dX\) 为其不变概率。它自伴，\(0\le K\le I\)，\(K1=1\)。令有限阿贝尔群 \(\mathcal Z\) 与之对易，保持 \(\nu\)。对 Wilson 可取 \(\mathcal Z=Z(G)^3\)，\(K\) 可直接用逐层 Gauss 平均的核。以下用同一平稳 Markov 链 \(X_j\)。也可以读每条缝上真实条件分布的额外变量，例如已积分的时间链接。

取非平凡特征 \(\chi\)，阶为 \(m\)，\(R=\psi_\chi/\psi_0\) 满足
\[
   KR=\eta R,\quad \|R\|_2=1,\qquad
   \alpha=1-\eta,\quad 0<\eta<1,\quad\delta=-\log\eta .
\]
取 \(R\) 的中心变换律为 \(\chi\)。只假设平凡特征中常数方向以外 \(K\le1-\gamma,\ 0<\gamma\le1\)，令
\(\theta=\alpha/\gamma\)，先限 \(0<\theta\le1/4\)。有一个整体相位，使得把调整相位后的 \(R\) 舍入到最近的 \(m\) 次单位根 \(\ell(X)\) 后
\[
 \boxed{\quad
   \|R-\ell\|_2^2\le C_m\theta,\qquad
   \|R-\ell\|_1\le C_m\theta(1+\log(1/\theta))=:\varepsilon_m .\quad} \tag{V1}
\]
若等距可任取最近根，所有范数相对 \(\nu\)。第一式是谱集中。第二式用于测任意有界读数时可以保住完整指数。

证明。由反向三角，\(|R|\) 的 Dirichlet 能至多为 \(\alpha\)，且其属于平凡扇区。故 \(1-(\mathbb E|R|)^2\le\theta\)，
\(\mathbb E(|R|-1)^2\le2\theta\)。取光滑复函数 \(F(z)=z^m\varphi(|z|)\)，\(\varphi=1\) 于 \([0,3/2]\)，在 \([2,\infty)\) 为零。\(F(R)\) 在平凡扇区，Dirichlet 能至多 \(C_m\alpha\)。平稳链上
\[
 \mathbb E|R(X_1)-R(X_0)|^2=2\alpha,\quad
 \mathbb E[R(X_1)-R(X_0)\mid X_0]=-\alpha R(X_0).
\]
在实二维作有界 Hessian 的 Taylor，**先取条件均值**，得
\(\|(I-K)F(R)\|_1\le C_m\alpha\)。令 \(b=\mathbb E F(R)\)。望远镜与平凡隙给每个整数 \(s\ge0\)
\[
  \|F(R)-b\|_1
       \le C_m s\alpha+e^{-s\gamma}\|F(R)-b\|_2
       \le C_m(s\alpha+e^{-s\gamma}\sqrt\theta).
\]
取 \(s=\lceil\log(1/\theta)/(2\gamma)\rceil\)。又
\[
  |F(z)|^2=1+m(|z|^2-1)+O_m((|z|-1)^2)
\]
全局成立，故 \(|b|^2=1+O_m(\theta)\)。转整体相位使 \(b\ge0\)，\(b=0\) 时任取。于是 \(F(R)-1\) 的一、二次绝对矩分别为 \(O_m(\theta(1+\log(1/\theta)))\)、\(O_m(\theta)\)。在 \(|R|\le3/2\) 上与最近根的距离至多 \(C_m|R^m-1|\)，其余部分两个矩都由 \(C_m\mathbb E(|R|-1)^2\) 控制。这证明 (V1)。

## 2　整段路径

设 \(t\) 为任意正整数，\(Y\) 为这 \(t\) 步内任意复有界可测量，\(|Y|\le1\)。用同一转移做插入，带电首态的归一读数为
\[
 \mathbb E_{\chi,t}Y
    :=\eta^{-t}\mathbb E\big[\overline{R(X_0)}R(X_t)Y\big].
\]
这是复线性泛函，总质量为一，未假定正性。写
\(W_t=\overline{\ell(X_0)}\ell(X_t)\)，\(b_t=\eta^{-t}\)。以 \(\mathcal D_t\) 记所有 \(|Y|\le1\) 的两读数之差的模的上确界，采用不除二的范数。则
\[
 \begin{split}
  \mathcal D_t
    &=\mathbb E|b_t\overline{R(X_0)}R(X_t)-1|\\
    &=\mathbb E|b_tW_t-1|+O_m(b_t\varepsilon_m),\\
  \mathcal D_t&\le
     (1+\csc(\pi/m))(b_t-1)+O_m(b_t\varepsilon_m).                 \tag{V2}
 \end{split}
\]
上确界的等式即使要求读数在同时中心平移下不变也成立。达到上确界可用两个完整端片之积的相位，未必是可收缩支撑上的局域词。把读数限于任意可收缩盒，仍有同一个上端。

第一步把 \(R=\ell+(R-\ell)\) 代入。两个一次项用 \(L^1\)，相乘的二次项用 (V1) 的平方及 Cauchy。由此也得 \(\mathbb E W_t=\eta^t+O_m(\varepsilon_m)\)。用单位根上的
\(|1-z|\le\csc(\pi/m)(1-\operatorname{Re}z)\)，得到末式。特别 \(m=2\) 时有
\[
             \mathcal D_t = 2\sinh(t\delta)+O(b_t\varepsilon_2),   \tag{V3}
\]
因为 \(W_t=\pm1\)。

## 3　保留复特征的整张有限表

再假设各 \(\chi^j,\ 0\le j<m\) 扇区的次谱均不超过 \(1-\gamma\)，用同一较小的 \(\gamma\) 定义 \(\theta\)。记首值为 \(\eta_j\)，含 \(\eta_0=1\)。则对每个 \(m\) 次根 \(z\)
\[
 \boxed{\begin{split}
   \Pr(W_t=z)&=\frac1m\sum_{j=0}^{m-1}\overline z^{\,j}\eta_j^t
                              +O_m(\theta),\\
   \mathcal D_t&=\sum_{z^m=1}\frac{|b_t z-1|}{m}
                  \sum_{j=0}^{m-1}\overline z^{\,j}\eta_j^t
                              +O_m(b_t\varepsilon_m).
 \end{split}}                                                        \tag{V4}
\]
式中余项一致于所有 \(t\)，没有对 \(\eta_j^t\) 使用小 \(t\) 展开。证明第一式时取 \(F_j(z)=z^j\varphi(|z|)\)。它属于相应特征，Dirichlet 能至多 \(C_m\alpha\)，故距该特征首方向的平方至多 \(C_m\theta\)。另一方面 (V1) 给 \(\|\ell^j-F_j(R)\|_2^2\le C_m\theta\)。即使舍入在等距集上打破了协变，\(\ell^j\) 距同一首方向的平方仍为 \(O_m(\theta)\)。其范数为一，分解到该方向和正交补就有
\(\mathbb E W_t^j=\langle\ell^j,K^t\ell^j\rangle=\eta_j^t+O_m(\theta)\)。
有限 Fourier 反演及 (V2) 即得。右侧主项是谱公式，若不另证明，不要求它在每个 \(h,t\) 逐项非负。

## 4　原格推论和使用边界

沿本文小盒范围，[SPECTRUM (19)](../spatial-well71/SPECTRUM.md) 允许取 \(\gamma=c\kappa\)，所有固定非平凡 \(\chi\) 满足 (V1) 的条件。故对任一固定逆幂长度以下的整数 \(t\)
\[
  |\mathbb E_{\chi,t}Y-\mathbb E Y|
      \le C_m t\delta_\chi+O_*(h^{-5/3}\delta_\chi),\quad |Y|\le1. \tag{V5}
\]
由 (E1) 和 \(\kappa^{-1}=O_*(h^{-2/3})\)，有 \(\gamma^{-1}\log(\gamma/\alpha)=O_*(h^{-5/3})\)。当 \(m=2,\ t\gg\gamma^{-1}(1+\log(\gamma/\alpha)),\ t\delta_\chi\to0\) 时，真实全端片范数渐近 \(2t\delta_\chi\)。若每个中性可读时长都只用 \(L^2\) 作一次 Cauchy，就会丢失这一量级。

(V1)–(V3) 也可用于大盒，但**需要独立支付**中性隙 \(\gamma\) 与 \(\alpha/\gamma\)。该方向没有从带电首能假定出一个更强的中性正下界。尤其不能用小盒的 (V5) 直接证明指定相的长程衰减。

## 5　为什么只用中性隙会有一个对数

考虑状态 \((i,\sigma)\in\{0,\ldots,N\}\times\{\pm1\}\)。取常数 \(0<p<q,\ p+q<1/2,\ \rho=p/q\)。每步向右的概率 \(p\)，向左 \(q\)，其余持有。零点的向左改成持有，最右点的向右改成留在原点位并把符号换成公平号。平稳层权 \(\pi_i=\rho^i/\sum_{j=0}^N\rho^j\)，两符号等权。链可逆，持有率至少一半，谱非负。中性块是无符号反射链 \(P\)，带电块为 \(P-p e_N e_N^*\)，最后一项指对角矩阵。中性隙至少 \((\sqrt q-\sqrt p)^2\)。确实对称化的 \(I-P=D^*D\)，第 \(i\) 行的差分 \(D\) 在 \(i,i+1\) 处为 \(\sqrt p,-\sqrt q\)，\(DD^*\) 的对角为 \(p+q\)，相邻为 \(-\sqrt{pq}\)。

设带电正幅度为 \(v_i,\ v_0=1\)，首值 \(1-\alpha\)。令 \(\Delta_i=v_i-v_{i+1}\)，则
\[
        p\Delta_0=\alpha,\qquad
        p\Delta_i=q\Delta_{i-1}+\alpha v_i\quad(0<i<N).
\]
因此 \(1\ge v_i>0\)，并且
\(c\alpha\rho^{-i}\le 1-v_i\le C\alpha\rho^{-i}\ (1\le i\le N)\)。
常数测试得 \(\alpha\le p\pi_N\)。反向用
\(\alpha\sum_i\pi_i v_i=p\pi_N v_N\)，若 \(v_N\ge1/2\) 直接得 \(\alpha\ge c\rho^N\)，否则用 \(1-v_N\le C\alpha\rho^{-N}\)。故
\[
             1-\sum_i\pi_i v_i^2\ \asymp\ N\alpha
                         \ \asymp\ \alpha\log(1/\alpha).
\]
取读数 \(Y=1_{\{i_0=0\}}\)。它在同时翻转符号下不变，对任意 \(t\)，带电首态与真空的读数相差
\(\pi_0(1/\sum_i\pi_i v_i^2-1)\)，已达到上述阶。若要求转移逐项严格正，可另以概率 \(\rho^{2N}\) 重抽全体平稳状态。两个首态不变，\(\alpha\) 的阶也不变。这说明只靠正转移和中性隙时不能普遍丢掉 (V1)–(V2) 中的对数。没有要求此链实现 Wilson 的局域作用。

