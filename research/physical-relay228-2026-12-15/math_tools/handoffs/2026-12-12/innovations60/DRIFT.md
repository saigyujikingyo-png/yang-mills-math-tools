# 三片真实律的反向 Hellinger 费用

本页在十月普通周期 Wilson 盒内给出离散漂移的平方和。只使用正的自伴转移和同一热圆的真实片边缘，无连续时间生成元近似。时间圆长 \(R\)，格距 \(a\)，\(T\) 为含 Gauss 平均、最大特征值归一的转移。令
\[
 K_b=T^{b/a},\quad Z(b)=\operatorname{Tr} K_b,\quad S(b)=\log Z(b),
 \qquad \pi(x)=K_R(x,x)/Z(R).
\]
本页各个实时间均取格点。完整真片 \(X_t\) 的参照为积 Haar，\(\pi\) 是其平稳密度。

## 1　单步对调

取 \(a\le l<R-a\)，
\[
 \omega_l(x,x',y)=K_l(y,x)\,T(x,x')\,K_{R-l-a}(x',y)/Z(R).
\]
这是 \(Y=X_0,X=X_l,X'=X_{l+a}\) 的联合密度。用上标 \(\top\) 对调后两张相邻片 \(X,X'\)，保留 \(Y\)。本文约定
\[
 H^2(P,Q)=\int(\sqrt{dP}-\sqrt{dQ})^2,\qquad
 D_l^+=I(Y;X'\mid X),\qquad D_l^-=I(Y;X\mid X').
\]
则
\[
               H^2(\omega_l,\omega_l^\top)
                  \le 12 (D_l^++D_l^-).                            \tag{16}
\]

证明。令 \(\nu(x,x')=T(x,x')K_{R-a}(x',x)/Z(R)\) 为相邻两片边缘。
\(P(x,dx')=\nu(x,x')\,dx'/\pi(x)\) 是 \(L^2(\pi)\) 上的非负自伴压缩。自伴和压缩由可逆 Markov 性给出，谱非负还用到两正核 \(T,K_{R-a}\) 的逐点乘积正定。可分别把核作 Gram 表示再取张量积，或对连续核用有限点正定和逼近。这里的相邻边缘与以 \(T\) 直接行归一得到的核可以不同。

记 \(p_j(x,y)=K_j(y,x)K_{R-j}(x,y)/Z(R)\)，
\(F_j(x,y)=\sqrt{p_j(x,y)/\pi(x)}\)。在 \(\nu(dx,dx')\,dy\) 下
\[
 \left\|\sqrt{\omega_l/\nu}-F_l(x,y)\right\|_2\le\sqrt{D_l^+},
 \qquad
 \left\|\sqrt{\omega_l/\nu}-F_{l+a}(x',y)\right\|_2\le\sqrt{D_l^-}.
\]
这是条件独立积的定义和 \(H^2\le D\)，后一个不等式可从
\(-\log u\ge 1-u\) 对平方根密度比积分得到。对于任意 \(F,G\in L^2(\pi\,dy)\)，
\[
  4\langle F,PG\rangle
     =\langle F+G,P(F+G)\rangle-\langle F-G,P(F-G)\rangle
     \le\|F+G\|^2 .
\]
故 \(\|F-G\|^2\le2\|F(x,y)-G(x',y)\|_{L^2(\nu\,dy)}^2\)。特别地
\(\|F_l-F_{l+a}\|\le\sqrt{2}(\sqrt{D_l^+}+\sqrt{D_l^-})\)。
从 \(\sqrt{\omega_l/\nu}\) 经 \(F_l(x,y),F_{l+a}(x,y)\) 到
\(\sqrt{\omega_l^\top/\nu}\) 用三角不等式即得 (16)。
若把相邻核换为确定性翻号，取 \(Y=X\)、\(X\) 为公平号、\(X'=-X\)，则两个条件信息全零，\(H^2=2\)。这一例说明消去相邻片移位时为何需要谱条件。

## 2　沿圆分账

写 \(S_*=S(R/4)\)，假设 \(R/(4a)\) 为整数。则
\[
 \sum_{R/4\le l<3R/4}(D_l^++D_l^-)\le 2S_*,
 \qquad
 \sum_{R/4\le l<3R/4} H^2(\omega_l,\omega_l^\top)\le24 S_* .       \tag{17}
\]
证明。记 \(\psi=\sqrt\pi\)。对物理长 \(L\) 的开弧，先取未归一参照
\[
             \psi(x_0)\ \prod_{j<L/a} T(x_j,x_{j+1})\
                        \psi(x_{L/a}).
\]
总质量为 \(\langle\psi,K_L\psi\rangle\le1\)，归一后是允许随时间改变的 Markov 链。令
\[
                h_b=E_{p_b}\log\frac{K_b(x,y)}{\psi(x)\psi(y)} .
\]
正核 Cauchy–Schwarz 给 \(K_b(x,y)\le\sqrt{K_b(x,x)K_b(y,y)}\)，再对边缘 \(\pi\) 用 Jensen，有 \(h_b\le S(b)\)。原圆弧律到归一参照的相对熵至多 \(h_{R-L}-S(R)\le S(R-L)\)。取 \(L=3R/4\)。链式法则分拆每步，给定本片的平均条件相对熵等于过往与下片给定本片的条件互信息加一项非负的条件相对熵。过往包括 \(X_0\)，故 \(\sum D_l^+\le S_*\)。将整段从 \(X_0\) 反读得到 \(\sum D_l^-\le S_*\)。最后用 (16)。

同一计算还给出两不交闭带 \(A,B\) 间的互信息。若两空隙长 \(b,c>0\)，则
\[
                  I(A;B)\le S(b)+S(c)-S(R).                         \tag{18}
\]
确切地说，用两个独立开弧参照，未归一密度平均对数比分别在两条缝给 \(h_b,h_c\)，再减 \(S(R)\)。每条参照总质量至多一，归一化后相对熵只减小，且大于等于 \(I(A;B)\)。若带内还观察真实时间边和细节，按原条件核在两段各自补抽，论证不变。也允许仅读取带的两个端片。

若 \(c\ge2b>0\)，还可只在较短的缝上用更精细的估计
\[
 I(A;B)\le S(2b)+2S(c)-2S(R)\le3S(2b).                            \tag{18b}
\]
事实上 \(K_b^2/Z(2b)\) 是一份概率密度，这里的平方为核的逐点平方。用 \(D(p_b\Vert K_b^2/Z(2b))\ge0\) 即有
\(h_b\le S(2b)+h_{R-b}-S(R)\)。代回 \(I(A;B)\le h_b+h_c-S(R)\)，用 \(R-b\ge c\) 得到 (18b)。等价地也可将同一相对熵写成 \(2h_b\le S(2b)+I_{p_b}(x;y)\)，再用 \(I_{p_b}\le I(A;B)\)。长空弧仍按 (18) 的 \(h_c\) 估计。

## 3　带偏移的两次使用

与[离散主式](../dual-innovation60/SHIFT.md)对齐。取 \(t=-\sigma\)，远片 \(v\) 遍历
\(\mathcal V=[R/3,5R/12]\cap a\mathbb Z\)。为避免端点近碰，令 \(1\le s\le\sigma\le s+1\le R/32\)，盒与格均足够大、足够细。令
\[
 \ell_+=v-t-a,\qquad \ell_-=R-v+t,\qquad
 \bar\sum B=\frac1{|\mathcal V|}\sum_{v\in\mathcal V}
                    \sum_{\sigma=s+a,s+2a,\ldots,s+1} B_{\sigma,v}.
\]
其中 \(1/a\) 为整数。两次使用 (16) 时 \(d=x,y\) 分别对应
\((X_t,X_{t+a},X_v)\) 和 \((X_v,X_{v-a},X_t)\)，第二个三元组沿负方向读取。两种三元组的 \(l\) 都是 \(\ell_-\)。固定 \(\sigma\) 时 \(v\mapsto\ell_-\) 单射、且 \(R/4\le\ell_-<3R/4\)，故由 (17) 与 \(|\mathcal V|\ge R/(24a)\) 得
\[
     \bar\sum\sum_{d=x,y}H^2(\omega_d,\omega_d^\top)
                       \le 1152\, S_*/R.                             \tag{19}
\]
真实标签在这一步尚未生成。界中只有整条原链的一次熵费用，不要求给定某一远片后仍有反射正性。
