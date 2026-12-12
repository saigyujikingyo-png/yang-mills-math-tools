# 任意三个周期上的单轴势

固定空间轴 \(i\)，另两轴为 \(j,k\)。令
\[
  m=L_i,\quad d=(L_j/m,L_k/m),\quad
  D=(1+d_1)(1+d_2),\quad V=L_iL_jL_k.
\]
仅要求 \(L_\ell\) 是不小于四的整数。这里的尺度 \(m\) 由被扭转的方向指定，未取最长轴。角 \(\theta\) 按模 \(2\pi\) 读，\(\delta=\operatorname{dist}(\theta,2\pi\mathbb Z)\)。记
\[
 \ell(p)=\sum_{\ell'=1}^3(2-2\cos p_{\ell'}),\quad
 \omega(s)=2\operatorname{arsinh}(\sqrt s/2),\quad
 \Omega(p)=\omega(\ell(p)).
\]
[主稿 AXIS (1)](../spatial-flux76/AXIS.md) 的一个色角贡献是
\[
 \Phi_i(\theta)=\sum_{p}\{\Omega(p+\theta e_i/m)-\Omega(p)\},
 \qquad p_\ell=2\pi a_\ell/L_\ell .
\]
和取每个剩余类一次，包括 \(p=0\)。用 \(F_m=m\Phi_i\)，以下 \(F_m,F,G\) 均依赖 \(d\)。

## 1　形状和首个格修正

定义连续形状
\[
 \boxed{\quad
 F(\theta)=\frac{d_1d_2}{\pi^2}
    \sum_{\substack{a\in\mathbb Z\setminus0\\ b,c\in\mathbb Z}}
      \frac{1-\cos(a\theta)}{(a^2+d_1^2 b^2+d_2^2 c^2)^2}.
 \quad}                                                        \tag{P1}
\]
当 \(L\) 是另一个参照长度，\(\alpha_\ell=L_\ell/L\)，则 \(L\Phi_i\) 的相应连续形状是
\[
 \alpha_i^{-1} F(\theta)=\frac{\prod_\ell\alpha_\ell}{\pi^2}
      \sum_{v\in\mathbb Z^3\setminus0}
      \frac{1-\cos(v_i\theta)}{(\sum_\ell\alpha_\ell^2 v_\ell^2)^2}.
\]
这个表达式在正的长宽比上连续。对每一组实际周期都先用其自身的 \(d\)，再看有无极限。以下比较和余项的常数**独立于三个周期及其比值**。
\[
 \begin{split}
 F_m(\theta)&= F(\theta)+m^{-2}G(\theta)
                     +O\big(m^{-4}D(1-\cos\theta)\big),\\
 G(\theta)&\asymp D(1-\cos\theta),\\
 F_m(\theta)-F(\theta)&\asymp m^{-2}D(1-\cos\theta),\\
 F_m(\theta)\asymp F(\theta)&\asymp
   \delta+(d_1+d_2)\delta^2\log(2\pi e/\delta)+d_1 d_2\delta^2 .
 \end{split}                                                     \tag{P2}
\]
在 \(\delta=0\) 取连续值零。这里 \(\asymp\) 表示有正的绝对常数上下夹逼。第三行包含每个 \(m\ge4\) 的严格方向，证明见 [ORDER](ORDER.md)。特别地，即使另两边很短，\(F_m=F(1+O(m^{-2}))\) 对所有角仍成立。对固定 \(d\)，靠近零有 \(F=|\theta|+O_d(\theta^2)\)，从而势的相对误差没有覆盖所有非零角的 \(c/m^2\) 下端。积分后的系数有这样的下端。

### 两种正项表示

定义
\[
 W_a^{\rm lat}=\int_{-\pi}^{\pi}\sum_{p_j,p_k}
             e^{-a\Omega(t,p_j,p_k)}\frac{dt}{2\pi},\quad
 W_a^{\rm c}=\int_{\mathbb R}\sum_{b,c\in\mathbb Z}
     e^{-a|(t,2\pi b/L_j,2\pi c/L_k)|}\frac{dt}{2\pi}.
\]
在前式把被扭转轴转写成第一个坐标，\(t\) 是连续辅助角，空间扭角已在下面的一维乘积中计入。则
\[
 F_m=2\sum_{n\ge1}\frac{1-\cos(n\theta)}{n}m W_{nm}^{\rm lat},
 \qquad F=2\sum_{n\ge1}\frac{1-\cos(n\theta)}{n}m W_{nm}^{\rm c}.
                                                                    \tag{P3}
\]
确实，\(\omega(s)=\int_{-\pi}^\pi \log(s+2-2\cos t)\,dt/(2\pi)\) 由分解为 \(e^{\omega}|1-e^{-\omega+it}|^2\) 直接积分。对 \(i\) 轴用根的乘积，得到 [AXIS (3)](../spatial-flux76/AXIS.md) 中的
\(\log(1+\sin^2(\theta/2)/\sinh^2(m\Omega/2))\)。
对数展开给 (P3) 首式，除去零测的单点后各项非负，可单调交换积分。连续式可直接把其右端的横向和作 Poisson 求和。在
\[
 q=(t,2\pi b/d_1,2\pi c/d_2),\quad
 r=|q|,\qquad
 \int_d f=\sum_{b,c\in\mathbb Z}\int_{\mathbb R}f(q)\,\frac{dt}{2\pi}
\]
的记号下，有 \(m W_{nm}^{\rm c}=\int_d e^{-nr}\)。三维径向积分给
\[
 \int_{\mathbb R^3} e^{-n|q|+i h\cdot q}\frac{d^3q}{(2\pi)^3}
               =\frac{n}{\pi^2(n^2+|h|^2)^2}.
\]
横向两维上的周期化连续，系数绝对可和，取 \(h=(0,d_1 b,d_2 c)\) 即得 (P1)。这一步对每个固定 \(d\) 成立，下面不用对形状退化的三维和取粗的绝对上端。

由欧氏范数和坐标绝对值和的等价、几何级数与连续 \(t\) 积分，
\[
       \int_d e^{-c n r}\asymp_c \frac{D_n}{n},\qquad
               D_n=(1+d_1/n)(1+d_2/n)                            \tag{P4}
\]
对任意固定 \(c>0\) 成立。故 \(F\) 与
\(\sum_{n\ge1}(1-\cos(n\theta))D_n/n^2\) 可比。拆出 \(n^{-2},n^{-3},n^{-4}\) 三种权，\(\delta\le 1\) 时在 \(n\le1/\delta\) 用 \(1-\cos(n\theta)\asymp n^2\delta^2\)，尾部用上端二。其余角的首项给下端。这样得到 (P2) 末式。又仅留 \(b=c=0\) 的连续项恰为
\(\theta(2\pi-\theta)/(2\pi)\) 对 \(0\le\theta\le2\pi\)，其余项对固定 \(d\) 有指数衰减的 Fourier 系数，给出尖点展开。

### 格色散修正

置
\[
 B(q)=\frac{1}{24}\left(r^3+\frac{\sum_{\ell=1}^3 q_\ell^4}{r}\right),
 \quad B(0)=0,\qquad
 G(\theta)=2\sum_{n\ge1}(1-\cos(n\theta))\int_d B(q)e^{-nr}.
                                                                    \tag{P5}
\]
在第一 Brillouin 区 \(|q_\ell|\le\pi m\)，Taylor 展开及紧集界给
\[
 c r\le m\Omega(q/m)\le r,\qquad
 m\Omega(q/m)=r-B(q)/m^2+O(r^5/m^4).
\]
\(r^3\) 项来自 \(\omega\) 展开，\(\sum q_\ell^4/r\) 来自空间色散。故
\[
 |e^{-nm\Omega(q/m)}-e^{-nr}(1+nB(q)/m^2)|
   \le C m^{-4}(nr^5+n^2r^6)e^{-cnr}.
\]
在区外将第一个指数置零，右端减小 \(c\) 并增大 \(C\) 后仍有效，因为区外 \(r\ge\pi m\)。横向 Nyquist 频率恰选一个端点，另一个按区外算。因此
\[
 mW_{nm}^{\rm lat}=\int_d e^{-nr}
          +\frac n{m^2}\int_d B(q)e^{-nr}
          +O\left(\frac{D_n}{m^4 n^5}\right),\qquad
 \int_d B(q)e^{-nr}\asymp \frac{D_n}{n^4}.                        \tag{P6}
\]
上端将 \(r^k\) 吸入指数再用 (P4)，下端取 \(1/n\le |t|\le2/n\) 并以 \(r^3\ge n^{-3}\) 控制。代入 (P3)，用
\(1-\cos(n\theta)\le n^2(1-\cos\theta)\) 及 \(D_n\le D\)，得 (P2) 前两行。首个正格修正和相同阶的全周期下界各自有独立证明。

## 2　角积分、次项和长短轴

记
\[
 I_m=\int_0^1\sqrt{2F_m(2\pi x)}\,dx,\qquad
 I=\int_0^1\sqrt{2F(2\pi x)}\,dx,\qquad
 I_2=\int_0^1\frac{G(2\pi x)}{\sqrt{2F(2\pi x)}}\,dx .
\]
则所有正长宽比一致有
\[
 I_m=I+\frac{I_2}{m^2}+O(m^{-4}\sqrt D),\qquad
 I\asymp I_2\asymp\sqrt D,\qquad
       \frac{I_m}{I}-1\asymp m^{-2} .                             \tag{P7}
\]
确实 \(D(1-\cos\theta)\lesssim F\lesssim D\)，且中心半圆两侧有一致下端 \(F\gtrsim D\) 对 \(\pi/2\le\theta\le3\pi/2\)。在非零角取平方根的一阶 Taylor 展开，余项除以 \(\sqrt F\) 有一致 \(O(m^{-4})\) 上界。最后的双侧用 (P2) 第三行及平方差公式。若取参照长度 \(L\)，题中的积分 \(I_i=\int_0^1\sqrt{2L\Phi_i(2\pi x)}\,dx\) 应读为 \(\alpha_i^{-1/2} I_m\)，极限取 \(\alpha_i^{-1/2} I\)。

按 [AXIS (6)](../spatial-flux76/AXIS.md)，基本表示 \(SU(2)\) 一次中心步的作用是
\[
    S_i^{\rm lat}=\pi\sqrt{2d_1d_2}\, I_m,\qquad
    S_i^{\rm c}=\pi\sqrt{2d_1d_2}\, I .                             \tag{P8}
\]
因为 \(|a_{-1}|=\pi,\ C_{\rm ad}=8\)。一般群非单位中心元只把公共前因子换成
\(\sqrt{d_1 d_2}\sqrt{C_{\rm ad}}|a_z|^2/(2\pi)\)。故同样有 (P7) 的相对比较。若保持比例并按整数倍同时放大，(P7) 还给出从某个绝对尺度以后严格递减到连续形状值。事实上 (P7) 的首个正修正从 \(m\) 到 \(m'\ge m+1\) 至少减少 \(c\sqrt D/m^3\)，余项至多 \(C\sqrt D/m^4\)。

同一格环面上，若 \(L_i>L_j\)，则任一非单位中心元满足
\[
  \Phi_i(\theta)<\Phi_j(\theta)\quad(\delta>0),\qquad
                  S_i(z)<(L_j/L_i)S_j(z).                         \tag{P9}
\]
保持横边不变，增大扭转方向的长度使 (P3) 首式每个非零贡献严格减小。保持轴长不变，增大横向周期则使各项和严格增加。具体在该横向以 \(0,\pm1,\ldots\) 的次序匹配整数频率，偶周期末端只取一个。既有频率的绝对角只会减小，另有新增正项。对调两边长度给首式，乘作用前因子给次式。连续形状也可从 (P3) 次式按相同单调性比较。

这里比较的是 [AXIS](../spatial-flux76/AXIS.md) 的标量扭角势及其作用积分。由这些量推出原格真谱隙，还要另行论证。特别在 \(m\) 随裸参数增长时，若指数写为 \(S_i^{\rm lat}/h\)，形状极限只直接给相对误差，不能从中删除可能发散的 \(m^{-2}/h\) 贡献。
