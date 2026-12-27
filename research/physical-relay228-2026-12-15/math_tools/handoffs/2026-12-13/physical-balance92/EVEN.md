# 同一对实或复高斯的任意偶矩

本页同时处理实、复和任意 Gamma 形状。两次输入相互独立，
每次在本征基给 \(X=\sum_i\lambda_i W_i\)，
\(\sum_i\lambda_i=1\)，各 \(W_i\) 服从形状 \(\alpha>0\)、率 1 的独立 Gamma 律。
实高斯取 \(\alpha=1/2\)，复高斯取 \(\alpha=1\)，共同尺度消去。
令 \(D=(X-Y)/(X+Y)\)。对任意实 \(M\ge1\)、\(K\ge M\)，以及任意整数 \(n\ge1\)，有
\[
      \boxed{\quad
       \mathbb E D^{2n}\le
           \prod_{j=1}^n\frac{2j-1}{2\alpha M+2j-1}.
      \quad}                                                         \tag{44}
\]
在秩 \(M\) 的平坦谱上取等，若有 \(0<\lambda_i<1/M\) 则严格。
不需要改变两份输入就可读所有 \(n\)。例如对实输入
\(\mathbb E D^2\ge 1/(M+1)\) 即给 \(K\le M\)。

## 1　逐次降阶

先取有限秩。写
\[
 L(t)=\mathbb E e^{-t(X+Y)}=\prod_i(1+t\lambda_i)^{-2\alpha},
 \qquad v_i=\frac{t\lambda_i}{1+t\lambda_i},\qquad u=\frac t{M+t}.
\]
于是 \(v_i\le u\)，且
\(L(t)\le(1-u)^{2\alpha M}\)，后者由
\(\log(1+t\lambda_i)\ge M\lambda_i\log(1+t/M)\) 给出。
令 \(h_k=[z^k]\prod_i(1-zv_i^2)^{-\alpha}\)。
在 \(e^{-t(X+Y)}\) 下展开 \(e^{zt(X-Y)}\)，对分母作 Laplace 积分，得
\[
      \mathbb E D^{2n}=2n\int_0^\infty L(t)h_n(t)\frac{dt}{t}.
\]
若 \(h_{k-1}=\sum_{|a|=k-1}w_a\)，其中
\(w_a=\prod_i(\alpha)_{a_i}v_i^{2a_i}/a_i!\)，上升阶乘，
则
\[
  k h_k=\sum_a w_a\sum_i(\alpha+a_i)v_i^2
           \le u\sum_a w_a\sum_i(\alpha+a_i)v_i ,
 \qquad
 t\partial_t(Lw_a)=2Lw_a\left(k-1-\sum_i(\alpha+a_i)v_i\right).
\]
故对任一非负多项式 \(\phi(u)\) 分部积分有
\[
   2k\int L h_k\phi\,dt/t\le \int L h_{k-1}\mathcal D_k\phi\,dt/t,
 \qquad
 \mathcal D_k\phi=2(k-1)u\phi+u(1-u)(u\phi)'.                         \tag{45}
\]
两端的 \(L h_{k-1}u\phi\) 均趋于零。
非零谱全为 \(1/M\) 时每步取等。

## 2　为什么所有中间多项式均为正

令 \(\phi_n=1,\ \phi_{k-1}=\mathcal D_k\phi_k\)。有恒等式
\[
            \phi_0=(2n-1)!!\,u(1-u)[u(2-u)]^{n-1}.                  \tag{46}
\]
给出一条不需要猜出中间系数的证明。
在任一整数秩 \(M\) 的平坦谱上 (45) 是恒等，无须预先知道符号。
此时 \(D=2U-1\)，\(U\sim\operatorname{Beta}(\alpha M,\alpha M)\)，
其偶矩恰为 (44) 的右端。
因此 \(\phi_0\) 对每个正实 \(\alpha\) 满足
\[
 {1\over 2^{n-1}(n-1)!}\int_0^1(1-u)^{2\alpha M}
            \phi_0(u)\frac{du}{u(1-u)}
 =\prod_{j=1}^n\frac{2j-1}{2\alpha M+2j-1}.
\]
将 (46) 的右端代入，以 \(s=(1-u)^2\) 换元，Beta 积分逐项相同。
\(\phi_0\) 含因子 \(u(1-u)\)，故取遍 \(2\alpha M\) 为正整数，
多项式矩的唯一性给 (46)。
现在反过来从 \(\phi_0>0\) 出发。由于
\[
  \frac{d}{du}\{(u/(1-u))^{2k-2}u\phi_k(u)\}
             =(u/(1-u))^{2k-2}\frac{\phi_{k-1}(u)}{u(1-u)},
\]
右侧正，左边括号在 0 点为零，逐级得到 \(\phi_k>0\) 于 \(0<u<1\)。

反复用 (45)，再取 \(L\le(1-u)^{2\alpha M}\)，便得 (44)。
若谱有无穷项，每个固定 \(t\) 上所有乘积、幂级数的有限阶系数及其一阶导数
都可在紧区间一致收敛。无穷远用任意多个固定正根使 \(L\) 衰减到任意指定的多项式阶，
\(h_j(t)=O_{\alpha,j}((1+t)^j)\) 由 \(\sum_i v_i^2\le t\) 得到。
包含严格中间根时，\(L<(1-u)^{2\alpha M}\) 及 (46) 还给严格余量。

(44) 可同时传给任意具有非负幂系数的 \(D^2\) 函数，在右侧可积时给有效上端。
这并不自动推出任意阈值的尾概率比较。对平坦谱时的方差，可直接用 (44) 的
\(2n\) 和 \(n\) 两个等式。

## 3　同一 \(K\) 下的反向极值

令 \(C_n(x)=\prod_{j\le n}(2j-1)/(2x+2j-1)\)，取 \(G\sim\operatorname{Gamma}(2\alpha,1)\)。
对任意 \(K\) 都有
\[
 C_n(\alpha)\,\mathbb E\left(\frac{G}{G+2\alpha(K-1)}\right)^{2n}
             \le \mathbb E D^{2n}\le C_n(\alpha K).                  \tag{47}
\]
左端为给定 \(K\) 一项的精确下确界。给定各根的两次模方和 \(G_i\)，
\(D\) 是独立对称量 \(D_i\sim2\operatorname{Beta}(\alpha,\alpha)-1\) 的凸组合，
系数为 \(\lambda_iG_i/\sum_j\lambda_jG_j\)。固定一个首根并保留其 \(D_1\)，
对其余的 \(D_i\) 用 Jensen，再对 \(\sum_{i>1}\lambda_iG_i\) 用 Jensen，即得左端。
令其余质量分给 \(N\ge K-1\) 个相等的根再令 \(N\to\infty\)。
两份余量都在均方中趋于同一常数，故下端可逼近。
对 \(K=1\) 原样取等。若还知道其它首批根，以上两次 Jensen 同样允许保留它们。

### 最大单项的更精确上端

当 \(\alpha=1,n=1\)，\(G\) 的密度是 \(g e^{-g}\)。取
\(z=2(K-1)\ge0\)，有
\[
       3\mathbb E D^2\ge 1-2z-z^2+
       (3z^2+z^3)e^z\int_z^\infty e^{-t}\frac{dt}{t}.               \tag{48}
\]
直接长除 \(g^3/(g+z)^2=g-2z+3z^2/(g+z)-z^3/(g+z)^2\)。
\(z=0\) 用极限。任何由普通热迹给出的 \(K\) 上端都可以代入，
因为积分原式关于 \(K\) 非增。

## 4　连续 \(SU(2)\) 的有限例

使用[第 91 轮 SITE](../physical-stein91/SITE.md) 的三个自环同一点空间、
时间 16 层、完整磁电与 Gauss 平均。将那里的 \(Z_{16}\) 区间直接代入 (47)–(48)，
两份独立复白噪声、真实八步半核得到
\[
\begin{array}{c|c}
  \beta & \mathbb E D^2\\\hline
  2.299188 &[.2825886773,.3314074144]\\
  2.510363 &[.2048647070,.3312420916]
\end{array}
\]
这是一份由原热迹反推的校准，未用浮点抽样去证明热迹。
该单点空间没有给出扩盒和细化的比较。

[moments.py](moments.py) 中的连分数包围可以直接从
\[
 I_j=\int_0^1 x^j e^{-zx/(1-x)}\,dx/(1-x)
\]
验证。\(I_0=e^z\int_z^\infty e^{-s}ds/s\)。
对 \(x^j(1-x)e^{-zx/(1-x)}\) 取导再积分给
\(jI_{j-1}-(2j+1+z)I_j+(j+1)I_{j+1}=-\mathbf1_{j=0}\)，首项在 0 时省去。
令 \(R_j=I_{j+1}/I_j\in[0,1]\)，有
\(R_{j-1}=j/(2j+1+z-(j+1)R_j)\)。由 \(R_{512}=0,1\)
两端向前递推再取 \(I_0=1/(1+z-R_0)\)，全过程为有理数。
更强的全谱相对方差由 [VARIANCE (49)](VARIANCE.md) 给出。
