# 两个原 Wilson 盒上的热异常

本页额外采用进行中的 [裸位移与尺度律 (R1)](../physical-renorm91/SCALING.md) 和 [定形主项 (T1)](../physical-renorm91/THERMODYNAMICS.md) 纸面结果。只需定形主项时用到后者。[BALANCE](BALANCE.md)、[COST](COST.md)、[JOINT](JOINT.md) 的判据本身均不以这两项为前提。

## 1　精确普通积分

固定真实表示，写 \(c=c_G\)，\(B_{N,p}\) 是同一 Oct 历史的原裸参数。
取物理单位 \(u_0\)，令 \(n\) 为趋于相应长度的原细格边数。对整数 \(m\ge2\) 比较
\[
   A=(m^4 n,n,n,n),\qquad C=(mn,mn,mn,mn).
\]
以同一 \(B_{N,p}+h\) 取 Wilson 权，在相应盒内记总面作用
\(\mathcal S=\sum_f [1-\mathrm{ReTr}(U_f)/\dim\rho]\)。
归一见十月 [Gauge.price](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L112) 和 [Wilson.energy](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29)；
裸参数斜率见 [slopeConstant](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L184)。
以 \(Z_{\rm raw}\) 表示未经真空减法的 Haar 配分。记
\[
 \begin{split}
 j_{m,N,p}(h)&=\log Z_{\rm raw}(A)-\log Z_{\rm raw}(C),\\
 T_{m,N,p}(h)&=E_{C,h}\mathcal S-E_{A,h}\mathcal S .
 \end{split}
\]
同体积故同裸真空项精确抵消，且 \(j'_{m,N,p}=T_{m,N,p}\)。
两项均含六个方向和全部格点。按 (R1)，在 \(h\) 的任意固定实紧集上一致有
\[
   j_{m,N,p}(h)\longrightarrow
      j_m(h)=J_{m^4}(-h/c),                                      \tag{46}
\]
其中 \(J_L\) 的尺度单位取 \(u_0\)。导数只需在分布意义收敛。
事实上，固定 \(s\) 与 \(H>s\)，先令 \(N,p\) 依原顺序趋于无穷，得
\[
 \lim_{N,p}\int_s^H T_{m,N,p}(h)\,dh=j_m(H)-j_m(s).
\]
这些量可在同一对盒用期望差读出，不需单独读任何一个的热力学真空。
不能在此把有限格强耦合 \(B_{N,p}+h\approx0\) 直接代入固定 \(s\) 极限。

## 2　热端锚和真实冷端

用 \(D=\dim G\) 及
\[
 f(r)=-2\sum_{n\in\mathbb Z^3\setminus\{0\}}\log(1-e^{-2\pi r |n|}),\qquad
 C_3=\pi^{-2}\sum_{n\in\mathbb Z^3\setminus\{0\}}|n|^{-4}.
\]
(T1) 的群常数和共同零模发散在同体积差中消去，得
\[
 j_m^+=\lim_{H\to\infty} j_m(H)
      =D[-\tfrac32\log(m^4)+f(m^4)-f(1)+(m^4-1)C_3].
\]
于是原面期望的积分
\[
 \mathcal T_m(x)=\lim_{H\to\infty}\lim_{N,p}
                       \int_{-cx}^H T_{m,N,p}(h)\,dh
\]
给出 \(J_{m^4}(x)=j_m^+-\mathcal T_m(x)\)。
对 \(m=2\)，[COST (16)](COST.md) 的一项充分条件为
\[
 \boxed{\quad
   \liminf_{X\to\infty}
   \frac{\sup_{0\le Y\le X}[\,Y j_2^+-\int_0^Y\mathcal T_2(x)\,dx\,]}
          {\log X}<15/4-\log2 .\quad}                            \tag{47}
\]
其中原格可一次用梯形权求积分，
\[
 \int_0^Y\mathcal T_m(x)\,dx=\lim_{H\to\infty}\lim_{N,p}
 \left[Y\int_0^H T_{m,N,p}(h)\,dh+
            \int_{-cY}^0(Y+h/c)T_{m,N,p}(h)\,dh\right].
\]
这一步先固定 \(Y,H\) 用有限格 Fubini，再用 (46) 的**原函数**局部一致收敛。没有使用导数的逐点收敛。

长时 \(b(x)\) 本身有原格的同体积读法。由
\(J_{m^4}=m^4 b+\log K_{m^4}-F(x+\log m)\)，
\(0\le\log K_{m^4}\le F(x)\)，对每个 \(m\ge2\) 有
\[
 \frac{j_m^+-\mathcal T_m(x)-F(x)}{m^4}\le b(x)
 \le\frac{j_m^+-\mathcal T_m(x)+F(x+\log m)}{m^4}.                 \tag{48}
\]
固定 \(x\)，由 \(F(x+\log m)\le C e^{2x}m^2\) 得
\[
                 b(x)=D C_3-\lim_{m\to\infty}m^{-4}\mathcal T_m(x).
\]
在 \(m\to\infty\) 前，所有原格极限与热端极限已取完。这条式子只要 \(m\) 固定时的短圆公式，不要求短圆误差随 \(m\) 一致。

## 3　仍有待检验的输入

正位移 \(H\) 趋大使物理长度变小，可计算 \(j_m^+\)。
冷端对应负位移 \(-cx\)；(47) 要求从这一端到热端的原面累计差达到相应大小。
即使 \(j_m^+\) 已知，较短一段热端积分也不能替代完整的下限。
固定有限格时面差可有两种符号，见 [连通反例](SIGN.md)。
该反例没有否定指定表示沿原轨道取极限后的符号假设。
