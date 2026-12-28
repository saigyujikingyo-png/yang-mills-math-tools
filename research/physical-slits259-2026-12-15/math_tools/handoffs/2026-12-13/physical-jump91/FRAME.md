# 连续窄带同时跳跃

沿用 [DETECTOR](../physical-entropy91/DETECTOR.md) 的完整热空间、相同位置的有限表和两向行列约束。
以 \(p_s=sP(s,\infty,\infty,\infty)=\lim_R R^{-3}\log K_R(s)\) 记同一张热表的对数迹密度。
\(Q[a,b]=\limsup_R q_R([a,b])\)。先固定 \(d\ge1/a\) 及所有谱窗和温度。
令
\[
 A=a-\tfrac1{2d},\quad h=\max(b,a+\tfrac1{2d})+\tfrac1d,\quad
 W=5D+34d,\quad \theta=\frac{A}{3h}e^{-1-sh}.
\]
则有
\[
 \boxed{\displaystyle
 Q[a,b]\ \le\
 \frac{384}{1-\theta/2}\frac hA\, e^{1+sh}\,W^3\,p_s .}               \tag{J3}
\]
尤其 \(a=1/s,\ b=2/s,\ d=s\) 时给出
\[
 \boxed{\displaystyle
 Q[1/s,2/s]\ \le\ 5\cdot10^9
       \left(1+\frac{5D}{34s}\right)^3 B(s),\qquad B(s)=s^3 p_s .} \tag{J4}
\]
常数有意保留为可直接核算的上端。它使用 [CROSS (J1)](CROSS.md) 给出的
半净间距，不要求完整相对论网。小盒内可用 \(|v|\le D\) 的实时间平移。
本页没有把任意正厚度的原欧氏词提升到这个代数。

更一般地，取绝对常数 \(C\)，有
\[
 Q[a,b]\le C (D+d)^3 p_s\, e^{s/d}
   \big[e^{sb}+ \log_+\min(b/a,1/(sa))\big],\qquad
      \log_+ x=\max(0,\log x).                                    \tag{J5}
\]
尤其 \(sa\ge1\) 时，额外的分辨率对数和窗宽比全部消去。
(J3) 对单窗直接用连续窄带。(J5) 对其再作有限次二分。

## 1. 一次 Fourier 变换同时选出整族跳跃

本页 Fourier 变换取 \((2\pi)^{-1/2}\int e^{-i\lambda t}\cdots dt\)。
令 \(\xi_d(t)=d^{-1/2}\xi(t/d)\)，其中
\[
    \widehat\xi(y)=c\,\cos^4(\pi y)\,{\bf1}_{|y|\le1/2},\qquad
    \|\xi\|_2=1 .
\]
\(\xi\) 实偶，四阶弱导数所需的频率端点条件成立。
记 \(I=[a,\max(b,a+1/(2d))]\)。同一表在位置 \(i\) 的平移为 \(O_{ik}\)。
以 \(v\in\mathbb R,\ \lambda\in I\) 作为两个新的 Lebesgue 指标，
\[
   T_{ik\lambda v}=\frac{\xi_d(v)}{\sqrt{2\pi}}
       \int_{\mathbb R}\xi_d(t)e^{-i\lambda t}\alpha_{v+t}(O_{ik})\,dt .
\]
先在向量上作强积分。因 \(\xi\in L^1\)、\(I\) 有限，任一固定盒的有限表满足
[PUMP](../physical-entropy91/PUMP.md) 要求的算子范数平方可积条件。
矩阵元乘子是 \(\xi_d(v)e^{ivx}\widehat\xi_d(\lambda-x)\)，
其中 \(x=E_j-E_l\)。故 \(T\) 只升能 \([A,h-1/(2d)]\)。
给定 \(x\in[a,b]\)，
\[
                 \int_I |\widehat\xi_d(\lambda-x)|^2d\lambda\ge1/2 .
\]
确实密度对称、从中心向外递减，给定长度且包含中心时单边摆放取最小值；
区间至少有一个半支撑长。起始态取原 \(R\) 圆热态，\(M\) 个位置遂给
\(q_0\ge M q_R([a,b])/2\)。

在任意有限低能截断上固定 \(i,k,\lambda\)，对向量 \(\zeta\) 考察
\(v\mapsto T_{ik\lambda v}\zeta\)。最高频率至多 \(h\)。
与 \(-i\partial_v\) 配对，实窗导数项的实部为零，得到 (90)。
另一方面，两个升能差只要共用同一 \(\lambda\) 就相差至多 \(1/d\)。
故 \(R_-=\sum TT^*\) 的带宽至多 \(1/d\le2A\)，与 \(b-a\) 无关。

## 2. 不随频带数增长的交换子矩阵

每个位置对的 \(C^\pm\) 块仍按 PUMP (89) 的次序。
把频率指标先逆变换回 \(t,t'\)，再在结果两边压回 \(I\)。
在 \(C^+\) 中左边取 Fourier 变换、右边取其逆，\(C^-\) 方向对调。
两边都是压缩。时域中先对 \(k,l\) 取块范数，依
[DETECTOR §三](../physical-entropy91/DETECTOR.md) 的行列不等式，上端为二，
外乘 \(|\xi_d(t)\xi_d(v)\xi_d(t')\xi_d(v')|\)。
对空间最大坐标环距 \(r\)，两组所有字母彼此对易，只要
\[
        |t+v-t'-v'| < (r-D)/2-2D .
\]
这里两组空间支撑的半宽和至多 \(D\)，两端各自已有的实时间半宽也是 \(D\)；
先按 (J1) 检查全部字母，再取生成代数。负右端不要求对易。
故余下的标量核用 Hilbert–Schmidt 得
\[
 \|C^\pm_{ij}\|\le
    2\,\mathbb P\{|T+V-T'-V'|\ge (r-5D)/2\}^{1/2}.
\]
四个大写实变量独立同密度 \(\xi_d^2\)。这只是估计标量核的积分记号。

单位尺度的偶矩以 \(m_{2k}\) 记，Plancherel 给出
\[
 m_{2k}=\frac{\pi^{2k}}{70}
        \sum_{j=0}^4 {4\choose j}^2(4-2j)^{2k}\qquad (1\le k\le4).
\]
因 \(\widehat\xi\) 在端点消失至四阶，取四次弱导数不会有边界分布。
对称性给
\[
 d^{-8}E(T+V-T'-V')^8
    =4m_8+336m_6m_2+420m_4^2+5040m_4m_2^2+2520m_2^4
    \le17^8 .
\]
用 \(\pi<22/7\) 便可作有理数检验。于是每个位置块都有统一上端
\[
                2\min(1,(W/r)^4),\qquad W=5D+34d,                  \tag{J6}
\]
其中 \(r=0\) 取二。\(r\ge W\) 时用了
\(34d/(r-5D)\le W/r\)。

固定任意小的空间网格间距 \(\ell>0\)，每轴用 \(\lfloor R/\ell\rfloor\) 点。
网格可以比读数支架还密，近块直接用二。
两个交换子矩阵的范数上端都可取
\[
 c(\ell)=2\sum_{n\in\mathbb Z^3}
    \min\{1,(W/(\ell |n|_\infty))^4\}.
\]
这是标量块范数的行列和。有限环用每个距离类的居中代表即可。
固定 \(\ell\) 先送 \(R\to\infty\)，再送 \(\ell\downarrow0\)。
因尾可和，分层积分得
\[
           \lim_{\ell\downarrow0}\ell^3 c(\ell)
              =2(8+24)W^3=64W^3 .                                \tag{J7}
\]

## 3. 降能率的三色分组和起始能量

令 \(c=c(\ell)\)。沿用 PUMP §二的截断递推
\(\|P_e R_- P_e\|\le c\lfloor e/A\rfloor\)。
把 \([nA,(n+1)A)\) 按 \(n\bmod 3\) 分成三色。同色各块间距严格大于
\(2A\)，由带宽知非对角块为零。每块压缩上端为 \(nc\)。
对 \(R_-^{1/2}\) 作用的三个向量用 Cauchy，得到
\[
                       R_-\le c_0 H,\qquad c_0=3c/A .              \tag{J8}
\]
取有限截断再放开时保留此二次型不等式。
在 PUMP (94) 去掉谱截断后取 \(u=e^{-1-sh}/(c_0 h)\)。
括号正好为一。由 (93) 对指数下端先积分，
\[
 \log K_R(s)+(s+1/h)E_0
       \ \ge\ J(u)\ \ge\ (1-cu/2)u q_0,\qquad cu=\theta .
\]
先除以 \(R^3\) 送大，\(E_0/R^3\to0\)，位置密度趋 \(\ell^{-3}\)。
再用 (J7)，得 (J3)。标准低窗有 \(h=3/s,\ A=1/(2s)\)，
\(\theta=e^{-4}/18\)，故 \(1-\theta/2>0.99\)。
由 \(384\cdot6\cdot 34^3 e^4/0.99<5\cdot10^9\) 得 (J4)。

最后将 \([a,b]\) 从右向左二分，右端 \(b_j=2^{-j}b\)；
末窗取 \([a,b_j]\)，允许退化为一点。每窗的两端之比至多二。
用 (J3) 时把 \(d\) 换成 \(3d/2\)，于是
\(h\le b_j+1/d,\ h/A\) 有绝对上端。
\(s b_j>1\) 的指数和至多 \(e^{sb}/(1-e^{-1/2})\)。
其余至多有 \(1+\log_2^+\min(b/a,1/(sa))\) 项。
这证明 (J5)。模糊极限闭窗的质量由先稍放宽、再收回窗口得到；
如 \(d=1/a\)，同放宽的下端一起微调 \(d\)。
