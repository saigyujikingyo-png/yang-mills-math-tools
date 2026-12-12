# 立方常数的逐维正项与独立区间

本页只用 [THETA (1167)](THETA.md) 的幂和归一。取相同三周期，\(\mathcal S_\square=\mathcal S(1,1,1)\)。由消去一个整数方向的递推，得到独立于三维热核分段积分的证书。令
\[
 K_1(a)=\int_0^\infty e^{-a\sqrt{1+y^2}}\,dy,\qquad a>0.
\]
则
\[
 \boxed{\begin{split}
   \mathcal S_\square={}&\gamma-\log(4\pi)+\frac{\pi}3+
                \frac{\zeta(3)}{\pi}
                   -4\sum_{n\ge1}\log(1-e^{-2\pi n})\\
      &\qquad+4\sum_{\substack{k\in\mathbb Z^2\setminus0\\n\ge1}}
                          \frac n{|k|} K_1(2\pi n |k|).
 \end{split}}                                                       \tag{1171}
\]
复算 [axisproof.py](axisproof.py) 得
\[
 \begin{split}
  -.4999618940995745439&<\mathcal S_\square<-.4999618940995745438,\\
   .4090528031904836347&<-\mathcal S_\square-\tfrac1{11}
                                               <.4090528031904836348 .
 \end{split}                                                       \tag{1172}
\]
第二个量对应 [MATCH](MATCH.md) 中 Lüscher 的 (4b)。本页计算 (1172) 不调用其他目录的数值常数。

## 1　维数递推

定义有限部
\[
   S_j=\lim_{\delta\downarrow0}\left[
       \log\delta+\int_\delta^\infty
                  t^{j/2-1}(\vartheta(t)^j-1)\,dt\right].
\]
由 \(\vartheta(t)=t^{-1/2}\vartheta(1/t)\)，这些极限存在，且 \(S_3=\mathcal S_\square\)。相邻两个的差无需对数，
\[
 \begin{split}
  S_{j+1}-S_j
    ={}&\int_0^\infty t^{(j+1)/2-1}(\vartheta(t)-1)\,dt\\
       &+\int_0^\infty t^{j/2-1}(\vartheta(t)^j-1)
                                         (\vartheta(1/t)-1)\,dt .
 \end{split}                                                       \tag{1173}
\]
这是把两个被积式相减后的逐点恒等式，右侧两项非负。首项为
\(2\Gamma((j+1)/2)\pi^{-(j+1)/2}\zeta(j+1)\)，
对 \(j=1,2\) 分别为 \(\pi/3,\ \zeta(3)/\pi\)。

第二项展开后需积分
\(t^{j/2-1}e^{-\pi(|k|^2t+n^2/t)}\)，其中 \(k\ne0,\ n\ne0\)。
\(j=1\) 时令 \(x=\sqrt t\) 并在 \(x\mapsto |n/k|/x\) 下平均，再取 \(z=|k|x-|n|/x\)，得整线 Gaussian 积分，结果为 \(e^{-2\pi|kn|}/|k|\)。合计即 (1171) 的对数级数。\(j=2\) 时令 \(t=(|n|/|k|)e^r\)。积分为
\(2|n| K_1(2\pi |n||k|)/|k|\)，因为对正负 \(r\) 配对后用 \(y=\sinh r\)。再合并正负 \(n\) 得 (1171) 最后一行。

最后
\[
  S_1=\lim_{\delta\downarrow0}\left[
     \log\delta+4\int_0^\infty e^{-\pi x^2}
                                  H_{\lfloor x/\sqrt\delta\rfloor}\,dx\right],
\]
\(H_n=\sum_{k=1}^n1/k,\ H_0=0\)。这是逐 \(k\ge1\) 作 \(x=k\sqrt t\) 再合并的结果。用 \(H_n-\log n\to\gamma\)，括号内合并成积分后由 \(C(1+|\log x|)e^{-\pi x^2}\) 控制。对 \(x<\sqrt\delta\) 用 \(|\log\sqrt\delta|\le|\log x|\)。因此
\[
     S_1=2\gamma+4\int_0^\infty e^{-\pi x^2}\log x\,dx
          =\gamma-\log(4\pi).
\]
最后一式由 \(\int_0^\infty e^{-\pi x^2}x^a dx\) 求一次导，及 Gamma 倍角式 \(\psi(1/2)=-\gamma-2\log2\)。代入 (1173) 即得 (1171)。

## 2　正项级数的尾界

最后一行改为按 \(r=|v|,\ v=n k\in\mathbb Z^2\setminus0\) 求和，每个向量的权是
\(4\sigma_2(d_v)/r\)，其中 \(d_v=\gcd(|v_1|,|v_2|)\)，
\(\sigma_2(d_v)=\sum_{n\mid d_v}n^2\le2r^2\)。
保留 \(r\le16\)，\(K_1(2\pi r)\) 用整线求和的一半，点 \(y=m/16,\ |m|\le192\)，步长 \(1/16\)，端点全权。对数级数改写为
\(4\sum_{j\ge1} e^{-2\pi j}\sum_{k\mid j} k^{-1}\)，保留 \(j\le16\)。下列四份绝对误差相加小于 \(10^{-20}\)。

* \(\sqrt{1+y^2}\ge(1+y)/\sqrt2\) 对 \(y\ge0\) 成立，故 \(K_1(a)\le\sqrt2 e^{-a/\sqrt2}/a\)。乘权后每向量少于 \(2e^{-4r}\)。按 \(h\le r<h+1\) 分圈，每圈至多 \(9h^2\) 个，舍去的向量总共至多 \(18\sum_{h\ge16} h^2 50^{-h}\)。
* 对 \(y=x+{\rm i}b,\ |b|\le1/2\)，主平方根有 \(\operatorname{Re}\sqrt{1+y^2}\ge\sqrt{3/4+x^2}\ge(1+|x|)/2\)。把 Fourier 积分移到两条边界之一，整线核的变换受 \(4e^{-a/2-|\xi|/2}/a\) 控制。按 \(1/16\) 周期化，求非零倍频和再除二，整线梯形误差至多 \(4e^{-a/2}/(a(e^{16\pi}-1))\)。用每向量权 \(\le8r\) 和 \(\sum_{v\ne0}e^{-3|v|}\le8\sum_{h\ge1}h20^{-h}<1/2\)，总误差小于 \(3/(e^{16\pi}-1)\)。
* \(|m|>192\) 的有限网格尾，由单调积分比较每个向量乘权后至多 \(2e^{-72r}\)，总和至多 \(16\sum_{h\ge1}h20^{-24h}\)。
* 对数级数尾至多 \(4\sum_{j\ge17} j\,400^{-j}\)。

脚本验证 \(e^3>20,\ e^4>50,\ e^{50}>10^{21}\) 并以有理数相加。前两种分圈分别用 Euclidean 范数和最大坐标范数，后一种的第 \(h\) 圈恰有 \(8h\) 点。

## 3　整数舍入和其他常数

用 \(10^{-60}\) 为整数区间单位。所有基本四则向外取整，根号用整数平方根和上端一单位。Machin 反正切按 50 项及首个余项，\(\log x\) 在 \(1\le x\le2\) 用 \(z=(x-1)/(x+1)\) 后的 \(2\operatorname{artanh}z\) 前 70 项，绝对尾不超过 \(3/3^{141}\)。负指数的输入至多 2048，先除 \(8192\)，在向下端用 36 次 Horner，平方 13 次。由 \(10^{60}<4^{37}37!\)，Taylor 余项低于一单位，初始累计取整至多两单位。每次平方后误差至多翻倍加一，故扩大 65536 单位和输入区间宽度即可，见 [上轮 RUN §2](../small-shape73/RUN.md)。

为求 \(\gamma\)，在 \(N=256\) 用
\[
 \left|\gamma-\left(H_N-\log N-\frac1{2N}
                 +\sum_{j=1}^6\frac{B_{2j}}{2j N^{2j}}\right)\right|
       \le \frac{|B_{12}|}{12 N^{12}} .
\]
对 \(1/x\) 在 \([N,M]\) 作 Euler–Maclaurin 再令 \(M\to\infty\)，以周期化 Bernoulli 多项式的 Fourier 级数绝对和控制余项即得。对 \(\zeta(3)\) 则用
\[
    \zeta(3)=\frac43\sum_{j\ge0}\frac1{2^{j+1}}
         \sum_{k=0}^j\frac{(-1)^k\binom jk}{(k+1)^3}.
\]
把内和写成 \(\frac12\int_0^\infty t^2e^{-t}(1-e^{-t})^jdt\)，它在 \([0,1]\) 内，对 \(j\) 先求和即可核对恒等式。故取 \(j<90\) 后绝对尾至多 \(4/(3\cdot2^{90})\)。这些步骤给出 (1172)。比较其他系数时，程序才使用 [HEAT](../spatial-match74/HEAT.md) 和 [第 72 轮 CERTIFICATE](../small-shape72/CERTIFICATE.md) 已证区间。
