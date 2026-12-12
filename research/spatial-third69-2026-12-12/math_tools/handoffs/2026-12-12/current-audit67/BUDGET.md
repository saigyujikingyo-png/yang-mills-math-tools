# 单片标签、小球概率与长空间轴上的热迹

用 [LOW (F1)](LOW.md) 的记号。记 \(h=\log(2+\beta)\)，
\[
  H_\beta=\gamma_G\log\beta+u_G\log\log\beta,\qquad
     R_m=1+\frac{m^4}{\beta^2}\log(2m),\qquad
  f_\beta=3a_G-\tfrac{3d}2\log\beta-d I_\infty+c_G^{(1)}/\beta .
\]
\(m\) 为二幂，\(\beta^{1/4}\le m\le c_0\sqrt\beta\)。常数只依群及原表示，\(c_0>0\) 足够小。由 [MASS (H1)](MASS.md) 代入 [LOW (F6)](LOW.md)，四条偶周期在 \([m,2m]\) 的环面有
\[
                        F=N f_\beta+H_\beta+O_G(R_m).               \tag{M1}
\]
因 \(N/(m^2\beta)=O_G(1)\)，此处只剩 [SHARP (66)](../spatial-maxwell66/SHARP.md) 中的一个对数余项。以下证明固定其中三条空间周期 \(l_1,l_2,l_3\)，另以 \(m\) 为时间周期时，按原转移首值归一的热迹满足
\[
             \boxed{\quad S(m)=H_\beta+O_G(R_m).\quad}              \tag{M2}
\]
进一步，给任意 \(X\ge 2m\)，三条空间周期 \(L_i\ge2m\) 且最大者为 \(X\)，\(V=L_1L_2L_3\)。任意 \(t\ge m\) 有
\[
 \boxed{\qquad
       S(t)/V\le S_2(t)/V\le
               C_G\bigg(\frac{h}{X m^2}+\frac{R_m}{m^3}\bigg).
                 \qquad}                                            \tag{M3}
\]
空间长度用格点整数，\(t\) 可用实数谱幂。特别地取不超过 \(\sqrt\beta\,h^{-1/4}\) 的最大二幂 \(m\)，当 \(X\ge\sqrt\beta\, h^{3/4}\) 时，
\[
           S_2(t)/V\le C_G\beta^{-3/2}h^{3/4},\qquad t\ge m .         \tag{M4}
\]
这在指定细格轨迹的长空间轴上较 [SHARP (62)](../spatial-maxwell66/SHARP.md) 少一个对数的四次根。小长宽比环面的 [LOW (F2)](LOW.md) 表明不能在所有 \(X\) 上省掉 (M3) 的首项。

## 1　直接在热圆概率下读一片

令 \(P\) 是 \(m\) 时间圆的原 Wilson 联合概率，取 [READ](READ.md) 的空间标签 \(Y=Y(0),\,Y'=Y(m/2)\)，\(\tau=\beta^{-1/2}\)。每个标签只读自己的空间片。固定 \(A_{\rm tail}>2\gamma_G+10\)，用 [COVER](COVER.md) 保证没有进入任何图的概率至多 \(\beta^{-A_{\rm tail}}\)。给定 \(p>3d+4\)，任意 \(s\ge1\)，任意目标 \(Y_*\)，有
\[
 \begin{split}
 P\{d_Q(Y,Y_*)\le2s\tau,\ d_Q(Y,Y')>s\tau\}
     &\le \beta^{-A_{\rm tail}}+ C_{G,p} e^{-H_\beta+C_G R_m}\,s^{3d-p},\\
 P\{d_Q(Y,Y_*)\le2\tau\}
     &\le \beta^{-A_{\rm tail}}+ C_{G,p} e^{-H_\beta+C_G R_m}.                 \tag{M5}
 \end{split}
\]
这是同时约束第一次读数和两次失配的估计。若仅分别控制两事件概率，后面的算子范数上端会损失信息。

证明在每张固定图中积分。按 (F3)–(F6) 和 (M1)，对任一原规范不变事件 \(\mathcal O\)，其在有限图内的概率上端是各图下列量的和，
\[
 C_a e^{-H_\beta+C_a R_m}\,\beta^{3k/2}
     \int_{|B_i|\le2d_a} e^{-c_a\beta Q(B)}\,
                         \mu_1(\mathcal O\mid b)\,dB.              \tag{M6}
\]
\(B_i=l_i b_i\)，\(Q(B)=\sum_{i<j}|[B_i,B_j]|^2\)。\(\mu_1\) 是固定图上的高模律。这里保留了 (F3) 的真实体积密度。令 \(A_b=\mathcal A(B)\) 为 [TUBE](TUBE.md) 中的三元组商类，\(D=d_Q(A_b,Y_*)\)。若 (M5) 第一行事件成立，则两个读数到 \(A_b\) 的距离之和至少为
\(\max(s\tau,D-2s\tau)\ge c(s\tau+D)\)。
由 [READ (K1)](READ.md)，
\[
  \mu_1(\mathcal O\mid b)\le
        C_{a,p}(1+q_b/\tau)^p (s+D/\tau)^{-p}.
\]
因 \(q_b^2\asymp Q(B)\)，多项式因子可由 (M6) 的半份低模指数吸收。在 \(D\le s\tau\) 及 \(2^j s\tau<D\le2^{j+1}s\tau\) 的各壳用 [TUBE (L1)](TUBE.md)。
\(\beta^{3k/2}\tau^{3k}=1\)，总计至多 \(C s^{3k-p}\) 乘共同指数。\(k\le d\)，故得第一行。第二行取 \(s=1\)，在 \(D\le4\tau\) 用平凡概率上端，其余壳用单个 \(Y\) 的相同矩估计即可。此证明没有给任一片附加跨时刻框架。

## 2　从小球到完整热迹

以 \(T_0\) 表未除首值的对称正转移，全顶点投影保留。令 \(A\) 为积分算子
\[
                     A=T_0^{m/2}/\sqrt{\operatorname{Tr}T_0^m}.
\]
下文取该算子的实非负核。两实际空间片的联合 Haar 密度正是 \(A(x,y)^2\)。算子范数平方是 \(e^{-S(m)}\)。以 \(d_Q(Y(x),Y(y))\le2\tau\) 为第一块，再以
\(s\tau<d_Q(Y(x),Y(y))\le2s\tau,\ s=2,4,\ldots\)
为其余块，对核乘相应指示，记 \(A_s\)。第一块取 \(s=1\)。标签空间有界，块数至多 \(C h\)。行 Cauchy 给
\[
 \begin{split}
 \|A_s f\|_2^2
  &\le\int\!\!\left(\int |A_s(x,y)|^2dy\right)
          \left(\int_{d_Q(Y(x),Y(z))\le2s\tau}|f(z)|^2 dz\right) dx\\
  &\le\|f\|_2^2\sup_{Y_*}
       P\{d_Q(Y,Y_*)\le2s\tau,\ (Y,Y')\text{ 属于该块}\}.
 \end{split}
\]
上式所有空间片积分均为概率 Haar。由 (M5)，对算子范数而非其平方作三角不等式，对二进 \(s\) 的级数收敛。漏失产生 \(O(h\beta^{-A_{\rm tail}/2})\)，其中 \(A_{\rm tail}\) 为上节选定指数。于是
\[
                         \|A\|^2\le C e^{-H_\beta+C R_m}.
\]
这给 (M2) 的下端。上端由 \(S(m)\le S_2(m)=2F(m)-F(2m)\) 与 (M1) 得到。特别地 \(0\le S_2(m)-S(m)\le C R_m\)，这项差才是以下延长空间周期所需的首值信息。

## 3　沿最长空间轴先作一次带截距的延伸

任取另外三条周期在 \([m,2m]\) 的偶数。以被延长的轴为转移时间，记另三周期之积为 \(W\)，沿此轴的原对数配分为 \(F(x)\)。当 \(X\ge2m\) 时
\[
                   F(X)=XW f_\beta+H_\beta+O_G((X/m)R_m).           \tag{M7}
\]
下端由 \(F(X)\ge F(2m)+(X/m-2)(F(2m)-F(m))\) 的凸割线和 (M1) 给出。上端由 \(F(X)\le X\log\lambda_0+S(m)\) 与
\[
          \log\lambda_0=(F(m)-S(m))/m=W f_\beta+O_G(R_m/m)
\]
给出。后式正是 (M2)。若仅有 (M1) 的截距，即使能证明两格长圆的共同对数项也无法在上端中减去这份截距。

取另外三轴为 \(m,2m,2m\) 及 \(2m,2m,2m\)，用 (M7) 在原时间方向组成双圆，
\[
                 S_2(m;X,2m,2m)\le H_\beta+C_G(X/m)R_m .
\]
余下两轴按 [第 62 轮 PRESSURE (49)](../variance62/PRESSURE.md) 逐一延长。每轴从 \(2m\) 到 \(L\) 的因子至多 \(L/m-1\)，不要求已延长轴为偶数。再用 \(S_2(t)\) 单调不增，除以 \(V\) 即为 (M3)。选定 \(m\) 后 \(R_m=O(1)\)，有 (M4)。

同格正谱的简单上端还给 \(I_N(w)\le 2 S(w)\) 于 \(2w\le N\)，见 [FAR (30)](../spatial-maxwell66/FAR.md)。所以长空间轴的完整片互信息也可使用 (M3)–(M4)。在物理格距 \(a_{\rm lat}\to0\) 且 \(\beta\asymp\log(1/a_{\rm lat})\) 的裸族上，仍有每物理空间体积 \(a_{\rm lat}^{-3}\) 的因子。这里没有证明固定物理时间时热迹总量有统一上端。

## 4　由同一估计得到的两个检验

首先，在 (M2) 的三条短空间周期上，存在至少
\(\tfrac12\exp(H_\beta-C_G R_m)\)
个含重数的 Gauss 态，其首值归一的负对数能量至多 \(C_G' R_m/m\) 格步倒数。确实令 \(x_i=(\lambda_i/\lambda_0)^m\)，\(D_j=\sum_i x_i^j\)。由 (M1)、(M2) 有 \(\log D_1,\log D_2=H_\beta+O_G(R_m)\)。当 \(x_i<D_2/(2D_1)\) 时总平方至多 \(D_2/2\)，其余每项平方至多 1。这给出数目和能量。因 \(H_\beta\) 增长，在 \(R_m=O(1)\) 的这些短圆上，靠大纯度启动[固定裸参数的扩盒](../spatial-record64/UNIFORM.md) 会失败。

其次，四条普通周期均至少 \(2m\) 且最大者为 \(X\) 时，体积 \(N\) 下有
\[
   \left|\frac{\log Z^{\rm raw}}{N}- f_\beta\right|
                  \le C_G\left(\frac{R_m}{m^4}+\frac{h}{X m^3}\right).
\]
先在其余三轴取 \(m,2m\) 的八种选择，(M7) 直接给出此界。其余三轴逐一延长，每次固定别的长度。若 \(y\ge2m\)，则 \(F(y)/y\le F(2m)/(2m)\)，由谱幂范数单调可知。下端用通过 \(m,2m\) 两点的凸割线。除以各自体积后，割线两系数的绝对值之和至多 3，故每次延长只把误差常数乘 3。取 \(m\) 为不超过 \(c_0\sqrt\beta\) 的最大二幂，在同一裸参数下令各周期无穷，给出热力学压力任意聚点与 \(f_\beta\) 相差至多 \(O_G(\beta^{-2}\log\beta)\)。这项体积误差在作物理热迹相消前仍需仔细核算。
