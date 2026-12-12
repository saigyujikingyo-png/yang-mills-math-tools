# 在同一裸格扩张消去常简并的热迹差

本页取固定紧矩阵群、固定酉表示、各向同性原 Wilson 作用。按[压力约定](../pressure55/README.md)每个面只取一次，Haar 为概率，所有扇区和 Gauss 平均均保留。长度为格步，空间三轴长度为至少三的整数，时间有整数作用实现，非整数仅在固定截面的正谱上使用。固定 \(\beta\ge0\)。写
\[
 F(u;\mathbf X)=\log Z^{\rm raw}(u;\mathbf X),\qquad
 \ell(\mathbf X)=\log\lambda_0(\mathbf X),\qquad
 S(u;\mathbf X)=F(u;\mathbf X)-u\ell(\mathbf X).
\]
原转移最大本征值为 \(\lambda_0\)。转移算子半正定，核逐点严格正，紧性和连续性给迹类，首值单重。以下所取实幂均至少一，若取导数则在大于一的内点。轴交换仅对整数周期的裸配分使用。沿一个轴 \(X\) 固定其余任何整数周期时，\(F(X)\) 凸，\(S(X)\ge0\) 递减，故 \(F(X)/X\) 递减。特别
\[
 \ell(X,Y,Z)=\lim_{w\to\infty}F(w;X,Y,Z)/w
\]
作为 \(X\) 的函数在整数点凸，且 \(\ell(X,Y,Z)/X\) 递减。沿整数 \(w\) 取极限即可。

## 1　从真实首值得到一个正的截面差

固定整数 \(3\le r<s\)，写 \(d=s-r\)。定义
\[
 \begin{split}
 B(\mathbf X)&=S(r;\mathbf X)-S(s;\mathbf X),\\
 P(Y,Z)&=d\,\big[\ell(r,Y,Z)-(r/s)\ell(s,Y,Z)\big],\\
 W(\mathbf X)&=B(\mathbf X)+
       P(X_2,X_3)+P(X_1,X_3)+P(X_1,X_2).
 \end{split}                                                       \tag{111}
\]
在区分长度对时加下标 \(r,s\)。三项都非负。再有
\[
 \frac{s}{d}P(Y,Z)=S(r;s,Y,Z)-S(s;r,Y,Z).
                                                                    \tag{112}
\]
右端的裸项由轴交换逐项消失。这是同一组有限截面上两个真实首值的差，也等于另添一条无限轴时双圆的密度乘适当常数。在所有长度的 \(F\) 中加入同一常数和同一体积项 \(c_0+c_4 u X_1 X_2 X_3\) 不改变 (111)。因而共同的简并、真空能密度、逐面归一标量均已消掉。若只把单一截面的能量零点重定，\(S\) 本身不变。计算 (112) 左端时要回到轴交换一致的原归一。

对每个 \(X_i\ge s\)，置
\[
      \theta_i=\frac{X_i-s}{d},\qquad
      p_i=1+\theta_i=\frac{X_i-r}{s-r},\qquad
      p=p_1p_2p_3 .
\]
星号表示所有尚未延伸的空间长度均取 \(s\)，例如 \(B_*=B(s,s,s)\)，\(P_*=P(s,s)\)。有
\[
 \boxed{\quad
  P(X_i,X_j)\le p_i p_j P_* ,\qquad
  B(\mathbf X)\le p\left[B_*+\sum_{i=1}^3
                    \frac{\theta_i}{p_i}P_* \right],\qquad
  W(\mathbf X)\le p W_* .
 \quad}                                                            \tag{113}
\]

**证明。** 固定 \(Y,Z\)，简记 \(F(u,v)=F(u;v,Y,Z)\)，\(\ell(v)=\ell(v,Y,Z)\)。对一个延伸长度 \(X\ge s\)，置 \(\theta=(X-s)/d\)。分别取上割线和下割线，
\[
 \begin{split}
 F(r,X)&\le F(r,s)+(X-s)\ell(r),\\
 F(s,X)&\ge F(s,s)+\theta\,[F(s,s)-F(r,s)],\\
 \ell(X)&\le (X/s)\ell(s).
 \end{split}
\]
第一行由沿 \(X\) 的归一热迹递减，第二行由凸性与 \(F(s,r)=F(r,s)\)，第三行由上文的极限。代入 \(B(X)=F(r,X)-F(s,X)+d\ell(X)\) 得
\[
        B(X)\le (1+\theta)B(s)+\theta P(Y,Z).                      \tag{114}
\]
同样沿任一剩余空间轴延伸 \(P\)。为避免假定无穷截面的新转移，先固定整数 \(w\)，用 \(f(u,v)=F(u;v,w,Z)\) 写
\[
 \begin{split}
       f(r,X)&\le(X/s) f(r,s),\\
       f(s,X)&\ge(1+\theta)f(s,s)-\theta f(r,s).
 \end{split}
\]
故 \(f(r,X)-(r/s)f(s,X)\le(1+\theta)[f(r,s)-(r/s)f(s,s)]\)，因 \(X+r\theta=s(1+\theta)\)。乘 \(d/w\) 取极限即得 \(P(X,Z)\le (1+\theta)P(s,Z)\)。在 \(W\) 的四项里，唯有 \(P(Y,Z)\) 与 \(X\) 无关，恰与 (114) 的 \(\theta P(Y,Z)\) 合并。三次即得 \(W\) 的上端。对 \(B\) 单独迭代，每步除以截至这一步的 \(p_i\) 连乘，则新加的上端是 \(\theta_i P_*/p_i\)，得到中式。证毕。

该上端可与[第 62 轮 (49)](../variance62/PRESSURE.md)及其一般比值版同时取小。对
\(D=F(r;s,s,s)-(r/s)F(s;s,s,s)=S(r;s,s,s)-(r/s)S(s;s,s,s)\)
有 \(B_*\le D\)，而 \(P_*\le(d/s)S(r;s,s,s)\le D\)，所以 \(W_*\le4D\)。旧式直接给 \(B(\mathbf X)\le pD\)。新式的收益取决于两种实际差分的大小。只取 \(D=O(\log(2+\beta))\) 时，不能凭这份上端断言 \(W_*=O(1)\)。

## 2　同中心曲率的扩盒式

设 \(q=s+d\)，记
\[
 J(\mathbf X)=F(r;\mathbf X)+F(q;\mathbf X)-2F(s;\mathbf X),
 \qquad
 Q(Y,Z)=d[\ell(r,Y,Z)+\ell(q,Y,Z)-2\ell(s,Y,Z)].
\]
由凸性、递减性和 \(\ell(q)/q\le\ell(s)/s\) 得 \(0\le J\le B\)，\(0\le Q\le P\)。定义
\(B_{s,X}(u)=S(s;u,Y,Z)-S(X;u,Y,Z)\)。有保留三个交叉项的精确公式
\[
 \begin{split}
 J(X,Y,Z)
   &=J(s,Y,Z)+\theta Q(Y,Z)\\
   &\hspace{1em}+2B_{s,X}(s)-B_{s,X}(r)-B_{s,X}(q)\\
   &\le J(s,Y,Z)+\theta [Q(Y,Z)+2B(s,Y,Z)] .                        \tag{115}
 \end{split}
\]
第一式在三个周期各用 \(F(u,X)-F(u,s)=(X-s)\ell(u)-B_{s,X}(u)\)，第二式用 \(B_{s,X}(s)\le\theta B_{r,s}(s)\) 的割线比较。若 \(X=s\)，各增量均取零。这里不要求三种横截面的能量中心相等。保留最后两个负项可消去在 \(u\) 上仿射的全部 \(B_{s,X}(u)\)。

以 \(\widehat B=p[B_*+\sum_i(\theta_i/p_i)P_*]\)，\(J_*=J(s,s,s)\) 记 (113) 的上端及初值，则
\[
  J(\mathbf X)\le
   \min\{\widehat B,\ J_*+2(\widehat B-B_*)-(p-1)P_*\}.             \tag{116}
\]
证明时按 (115) 逐轴推进，\(Q\le P\)。第 \(i\) 步用 \(\pi_{i-1}=\prod_{j<i}p_j\) 和同一 \(\widehat B\) 的前 \(i-1\) 步值，新增量至多
\(2\theta_i\widehat B_{i-1}+\theta_i\pi_{i-1}P_*
 =2(\widehat B_i-\widehat B_{i-1})-(\pi_i-\pi_{i-1})P_*\)。
当扩张很小且 \(J_*\ll B_*\) 时，第二式可保留初始曲率相对于热迹差的小量。

## 3　整数邻尺度和物理步宽

若 \(r'=\alpha r,\ s'=\alpha s\) 均为整数，\(\alpha\ge1\)，同一截面有
\[
 B_{r',s'}\le\alpha B_{r,s},\qquad P_{r',s'}\le\alpha P_{r,s}.
\]
第一项是 \(S\) 的割线单调。第二项可将 \(\ell\) 在整数间线性延拓为凸函数，\(\ell(\alpha r)-(r/s)\ell(\alpha s)\) 的几乎处处导数是 \(r[\ell'(\alpha r)-\ell'(\alpha s)]\le0\)。因此
\[
  W_{r',s'}(s',s',s')\le
       \alpha\left(\frac{s'-r}{s-r}\right)^3 W_{r,s}(s,s,s).        \tag{117}
\]
若 \(r'=r+k,\ s'=s+k\) 且 \(k\ge0\) 为整数，第一项可去掉 \(\alpha\)，第二项也成立。确实
\[
 \frac{P_{r,s}}d=[\psi(r)-\psi(s)]+\frac{d}s\psi(s),\quad
 \psi(u)=\ell(u)-u\lim_{v\to\infty}\ell(v)/v
\]
非负凸且递减，极限由 \(\ell(v)/v\) 递减及原有限作用的线性下端存在。两括号随平移不增。因此右端改为 \((1+k/d)^3 W_{r,s}(s,s,s)\)。固定比值的多次放大没有隐藏增益。设 \(c=s/(s-r)>1\)，则
\((1+c(u-1))(1+c(v-1))-[1+c(uv-1)]=c(c-1)(u-1)(v-1)\ge0\)。

最后取 \(L=R/a\)，\(X_i=L\)，\(3\le r<s\le L-1\)。对任意整数 \(1\le h<L-1\)，\(L-1-h\ge r\)，有
\[
 J_{L-1}(h)\le B_{L-1-h,L-1}(\mathbf X)
          \le \frac h d B_{r,s}(\mathbf X).
\]
这里 \(J_u(h)=F(u-h)+F(u+h)-2F(u)\)。后一式用 \(S\) 割线的两个端点均右移。按[同中心的锐比较 (30)](../arc-pressure62/LAYER.md)，令
\(A(z)=\operatorname{arcosh}\exp(z/2)\)，得到
\[
 \boxed{\quad
 \frac{F(L-2)+F(L)-2F(L-1)}{a^2}
     \ \le\ \frac{ A(h\widehat B/d)^2}{(ah)^2}.
 \quad}                                                            \tag{118}
\]
可取 \(h=L-1-r\)。若 \(s=L-1\)，则 \(h=d\) 时还能把 \(\widehat B\) 换成 (116) 的较小上端。导数版本把中心换成 \(L\)，令 \(h\le L-r\)，由同一比较得到物理导数 \(a^{-2}F''(L)\) 的同式上端。这里 \(F''\) 以格步为变量。取 \(s\asymp L,\ d\asymp L,\ L-1=s\) 时只需相邻整数扩张，三个 \(\theta_i=1/d\)。若取一个远短于 \(L\) 的初值，(113) 的体积因子及 \(h/d\) 仍需支付。也可同时使用 \(J_{L-1}(h)\le S(r;\mathbf X)\)，它不保留常简并。

对十月细化的半单群，(118) 没有给出固定物理长度的细化一致上端。它把完全不变的简并消去了，把会随长度改变的热迹差和真实首值截面差保留为待估计量。[局部有限化](LOCAL.md)给出逐盒验证这些量的方法。[两种反向检验](OBSTRUCTION.md)说明必须再加入动力学控制。

