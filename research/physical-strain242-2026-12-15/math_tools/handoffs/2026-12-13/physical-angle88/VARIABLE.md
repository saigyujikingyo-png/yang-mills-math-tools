# 逐步缩短半缝时间，去掉 \(7/3\) 次幂旁的对数

本页用 [STEPS](../physical-scale88/STEPS.md) 的单轴矩延拓和
[CUBIC (52)–(53)](../physical-scale88/CUBIC.md)。
所用尺度是选择的一张第二层实形状表。若普通 \(T^3\) 在短时 \(s=T/m\)
的真空归一迹至多 \(K\ge1\)，则
\[
 \boxed{\quad m\ge 2^{19}K^{7/3}
     \quad\Longrightarrow\quad T\Delta_\xi\ge24K^{1/3}
              \quad\text{对每个指定支撑相}.\quad}                \tag{61}
\]
纯度 \(Z(2s)/Z(s)^2\ge 1/K\) 也足够。故若有支撑相无正隙，则
\[
             -\log P_{\rm th}\ge \log Z_0(s;T,T,T)>
                         \frac37\log\frac{m}{2^{19}} .           \tag{62}
\]
本页只证明阈值推论，未证明真实 Wilson 体系达到此阈值。

## 1　参数

取 \(T=1,\ h=\lceil3K/2\rceil,\ k=h-1,\ W=21K/20\)。
若 \(K\le16\)，则 \(2^{19}K^{7/3}\ge65536 K^3\)，直接用 (53) 即得。
其余情形取
\[
  d=\min\{j\ge0:256\cdot 2^{3j}\ge K^2\},\quad
  n=2^d,\qquad m\ge 2^{19}h n^2 .                              \tag{63}
\]
确实 \(d\ge1,\ n^3<K^2/32\)，故 \(h n^2<K^{7/3}\)。
对全体 \(X_i\ge1,\ V=X_1X_2X_3\le512n^3\)，只要 \(u\ge 2V/m\)，有
\[
       Z_0(u;\mathbf X)\le W,\qquad
       \tau_h((e^{-uE_i(\mathbf X)})_i)
          \le W e^{-(7/20)(um/(2V)-1)} .                         \tag{64}
\]
这是 [STEPS (57)](../physical-scale88/STEPS.md) 的体积形式。
为避免将单边长度也限在 \(8n\)，可由 [CENTERED (43)](../physical-scale88/CENTERED.md)
在三根轴上逐次直接验证。取 \(r_0=1/m,\ r_i=X_i r_{i-1}/(1-X_i r_{i-1})\)，
\(1/r_3=m/V-1-1/X_3-1/(X_2X_3)\ge m/(2V)\)，故三乘子之积至多
\(\exp(7V/m)\)。这里 \(m/V\ge1024h/n\ge 1024\)，
\(n\log K/h\le(2/3)K^{-1/3}\log K\le2/e<1\)，
所以 \((e^{7V/m}-1)\log K\le 14n\log K/(1024h)<\log(21/20)\)。
在 \(2V/m\) 时第 \(h\) 个根至多 \(W/h\le7/10\)，得 (64)。

## 2　让两项误差同阶

在 \(j=0,\ldots,d+2\) 记
\[
   b=2^j,\qquad r=2^{(d+2-j)/2},\qquad b=4n/r^2,\qquad
   t_j=nr,\qquad Q_j=240r-127 .
\]
将证
\[
       A_c(t_j;\mathbf X)\le e^{-Q_j h}
       \qquad(1\le X_i\le 2b,\ \ c\text{ 为任一空间半移方向}). \tag{65}
\]
首次 \(V\le8\)，由 (64) 及 [HARMONIC (43)](../physical-shear86/HARMONIC.md)
\[
  A_c(t_0;\mathbf X)
     \le2W\exp[-\pi(t_0 m/16-1)/W^2]\le e^{-Q_0 h}.
\]
因为 \(t_0m/16-1\ge32767h n^3 r\)，
\(\pi\cdot32767/[256(21/20)^2]>300\)，且 \(\log(2W)\le h\)。

固定 \(j<d+2\)。**在本步内始终用时间 \(t_j\)**，依次将三根边分别从
\([1,2b]\) 扩至 \([1,4b]\)。对 \(2b<x\le4b\)，令
\(l=\lceil 2k(x-b)/b\rceil\le6k\)，取样
\(x_i=b+i(x-b)/l,\ 0\le i\le 2k\)。
横向普通谱和沿 \(x\) 半缝的有号谱分别从 \(b,b/2\) 开始计费，
空间分别为 \((t_j,y,z),(2t_j,y,z)\)。两者体积均满足
\[
      V\le32 t_j b^2 =512n^3/r^3,\qquad
      \frac{(b/2)m}{2V}\ge
               \frac{m}{128t_j b}\ge1024h r .
\]
故由 (64)，两种尾项均至多 \(e^{-Q_j h}\)。沿 \(y,z\) 的半缝换为横向时间后
为正谱，无尾界要求。全部采样和外推点，在两个时间方向的普通真空归一迹
都在 \([1,W]\)。原方向 \(V\le(4b)^3\le512n^3\)，且 \(t_j\ge n\)。
所以如 [STEPS §2](../physical-scale88/STEPS.md)，来回换分母至多 \(h^2\)。
[有号矩 (27)](../physical-scale88/RECURRENCE.md) 的费用至多 \(2^{10h-1}\)，
每轴合计 \(h^2 2^{10h-1}\le e^{10h}\)。三轴后有
\[
                A_c(t_j;\mathbf X)\le e^{-(Q_j-30)h}.             \tag{66}
\]

**步末才换时间。** (66) 中每个负号能量至少 \((Q_j-30)h/t_j\)。
在新盒取 \(u=2V/m\le n/(512h)\)，收取一次 (64) 后，
\[
 A_c(t_{j+1};\mathbf X)
       \le 2W\exp[-(1/\sqrt2-u/t_j)(Q_j-30)h]
       \le e^{-Q_{j+1}h}.
\]
最后利用
\[
 (Q_j-30)/\sqrt2-Q_{j+1}=127-157/\sqrt2>15,\qquad
 (u/t_j)(Q_j-30)h\le240/512<1 .
\]
因此初值无须为每次放大都在同一热时间支付一次 \(30h\)。
几何选择 \(t_j\propto b^{-1/2}\) 使旧方向的半移指数和横向的尾部指数同阶。

## 3　最后一段

当 \(j=d+2\)，有 \(r=1,\ t_j=n,\ 2b=8n,\ Q_j=113\)。
在这一范围 \(nm/(2V)\ge512h\)，故 (64) 普通尾项亦小于 \(e^{-113h}\)。
因此 [CUBIC (52)](../physical-scale88/CUBIC.md) 适用，给
\(T\Delta_\xi\ge16h/n\ge24 K^{1/3}\)。这是 (61)。
除固定尺度阈值外的假设与 [STEPS](../physical-scale88/STEPS.md) 相同。对不同 \(K\) 不要求 \(d\) 或细化精度统一。
