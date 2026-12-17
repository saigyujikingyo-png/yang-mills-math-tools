# 一份近锚预测控制长圆的全部普通热迹

本页给出本轮通向红外的最短入口。只使用一份固定物理距离的锚片预测。
更新时只给定高斯报告，**真实锚片本身也更新**。这排除了固定真值带来的额外零频。
对连通群，每个有限格的零谱在此读数上严格为零。对有多个连通分支的群，
全部上端仍成立，必须保留分支带来的零频。

固定普通 Wilson 圆，空间体积 \(V_3\)，时间长 \(s\)，格距 \(a\)。
选 \(0<\tau<s/2\)，例如 \(\tau=2\) 为固定物理时间，取 \(s/2,\tau\) 均对齐。
\(\tau\) 不随 \(s\) 增长。沿用 [BRIDGE](BRIDGE.md) 的高斯报告
\(Y_r=\sqrt r\,U+N,\ U=X_0\)，及真预测
\[
  f_t=E[U\mid Y_r,X_t]-E[U\mid Y_r],\qquad
  \langle f,g\rangle_*=\tfrac12\int_0^\infty E\langle f,g\rangle\,dr .
\]
取 \(f=f_\tau\)。对 \(Y_r=y\) 的条件概率，所有原边都自由，另有一个只在各锚边分别作用的单边势，
\[
  d\mu_{r,y}\ \propto\ e^{-\beta S-\frac12|y-\sqrt r X_0|^2}
                              \prod_e dU_e .
\]
对它取 \(D=\beta^{-1/2}\nabla\)，\(A_y=D^*D\)，正号和人工时间与 [DYNAMICS](DYNAMICS.md) 相同。
记 \(Y=A_y/a^2\)。不再把 \(U,N\) 当作需要冻结的种子。预测函数只读取固定 \(r,y\) 和目标片 \(X_t\)。
记
\[
 d=s/2-\tau,\qquad v^2=5/4,\qquad
 T_s=\frac{4d^2}{3\pi^2 v^2}=\frac{16d^2}{15\pi^2},\qquad
 {\cal R}_{s,\tau}
      =\frac1{V_3}\langle f,(1+T_s Y)^{-2} f\rangle_* .
\]
\({\cal R}\) 可以由同一平衡起点作两次独立的指数时长更新，
各时长均值为 \(T_s/a^2\) 个原扩散时间单位，再取两个末端真预测的内积。
等价地，在一个平衡起点和一次形状二、尺度 \(T_s/a^2\) 的 Gamma 时长末端取内积。
实际估计还须覆盖全部 \(r\) 或为截去的积分付费。

**普通热迹上端。** 对任何固定 \(s,\tau\)，若 \(S_\tau/V_3\) 有界，则
\[
 \boxed{\quad
      \limsup_{a\downarrow0}\big[S_s/V_3-2{\cal R}_{s,\tau}\big]\le0 .
      \quad}                                                       \tag{N43}
\]
允许空间盒变化而保持该有界性。\(S_s=\log\operatorname{Tr}(\mathsf T/\|\mathsf T\|)^{s/a}\)
保留全部 Gauss 扇区与重数。此处 (N43) 是无额外动力学前提的上端。
第 4 节给出的同一结论也可用单基点非阿贝尔面更新、或两基点的三面更新。
这些动力学均在原 Wilson 后验上运行。

## 1　两个位置的精确消元

令 \(g=f_{s/2}\)，\(p=\|f\|_*^2,\ q=\|g\|_*^2,\ c=\langle f,g\rangle_*\)。
取 [BRIDGE (N18)](BRIDGE.md) 的两位置证明，
直接用实际角度 \(|c|/\sqrt{pq}\)，可得
\[
        \frac{S_s}2 + A_s(s-d)
        \le \frac{|c|^2}{pq+|c|^2}p-A_s(s-\tau)
        \le \frac{|c|^2}{q}.                                      \tag{N44}
\]
\(A_s\) 是同页的热核余量。若 \(q=0\) 则 \(S_s=0\)。
这一步只用真预测的联合律，故也适用于本页的后验更新。
预测在每个 \(r,y\) 下均值为零。若 \(G\) 连通，椭圆扩散的零谱只有常数，
此处 \(Y\) 在有限格就没有该读数的零谱权。
若改为给定真实锚，\(E[f\mid U,Y_r]\) 一般非零，且不能靠多跑扩散消失。
例如单个 \(r\) 上
\(E\langle U-E[U\mid Y_r],f\rangle=E|f|^2\)，故非零预测总有真锚投影。

## 2　高斯报告不改变传播速度上端

给定 \(r,y\)，锚势的所有跨边 Hessian 块为零。它可以有很大的单边二阶导数，
下列估计不对这些项取绝对值。对任意 \(z>0\) 有
\[
 \left|\frac1{V_3}\langle g,Y(Y+z^2)^{-1} f\rangle_*\right|
  \ \le\ \frac{\sqrt{p q}}{V_3}\exp[-\eta (d/a-2)_+] ,
 \qquad
 \begin{cases}
  a^2 z^2=2(\cosh\eta-1) w(\eta),\\
  w(\eta)=\dfrac{3+2e^{\eta/2}}{2\sqrt{2+2e^{\eta/2}}}.
 \end{cases}                                                       \tag{N45}
\]
特别 \(\eta/a\to z/v\)。

证明。沿用 [CUT (N12)](CUT.md) 的 \({\cal B}, W\)，其中作用多出报告项除以 \(\beta\)。
先取光滑源。令 \(u=(A_y+a^2 z^2)^{-1}f,\ Z=Du\)，则
\((W+a^2 z^2)Z=Df\)。在时间圆上把与锚片相接的两个单位时间间隔赋零长度，
其余各间隔长一。令 \(\ell\) 为到源片的这种最短路距离，截到 \((d/a-2)_+\)，
时间边取相邻整数端点的平均数。于是每层坡度为 \(0,\pm1\)，
锚相邻层没有坡度。取 \(b_e=e^{\eta\ell_e}\)。
在 \(Df\) 支撑上 \(b=1\)，在 \(Dg\) 支撑上 \(b=e^{\eta(d/a-2)_+}\)。
由加权分部积分，
\[
 \begin{split}
 \|f\|^2&\ge \Re\langle f,A_y u\rangle
             =\Re\langle b^2 Z,(W+a^2z^2)Z\rangle\\
  &\ge \|{\cal B}b Z\|^2+
             [a^2z^2-2(\cosh\eta-1)w(\eta)]\|b Z\|^2 .
 \end{split}
\]
第二行的展开只涉及原面的混合 Hessian。具体地，每对不同边额外贡献
\(2[\cosh(\eta(\ell_e-\ell_l))-1]\Re\langle b_e Z_e,(\nabla^2_{el} S)b_l Z_l\rangle\)。
对完整坡层使用 [第 67 轮 (818)–(821)](../../2026-12-12/bulk-seven67/HORIZONTAL.md)。
半步与整步的权比至多 \(1/4\)，水平散度式只在这些坡层的端点使用。
在所有非锚站点，\(f\) 和条件律保持局部规范不变性，故 \(u\) 水平。
锚站点的规范对称被报告打破，因其相邻层权比为一，即 \(b\) 在这些层恒定，
无需在该处用水平散度。故所列 \(w(\eta)\) 有效。
若完全不用水平性，直接 Cauchy 给 \(w=3/2\)，此时可取 \(v^2=3/2\)。

由 \(\langle g,A_y u\rangle=\langle Dg,Z\rangle
=e^{-\eta(d/a-2)_+}\langle(g,0),{\cal B}b Z\rangle\) 得 (N45)。
光滑逼近后，对 \(r,y\) 与向量分量一次 Cauchy 即可。
整个推导不需要高斯报告的强度、维数、取值有共同上端。

## 3　支撑有限的平方检验

在紧化半轴 \([0,\infty]\) 上取
\((f,g)\) 的 \(Y\) 谱矩阵，内积用 \(\langle\cdot,\cdot\rangle_*/V_3\)。
质量有界，因为 \(p,q\le2S_\tau\)。取任意弱极限，第一对角测度记 \(\mu\)，
交叉测度记 \(\nu\)。由 (N45) 与
[第 67 轮 (822)–(823)](../../2026-12-12/bulk-seven67/WAVE.md)
的实轴矩论证，
\[
 \nu(\{\infty\})=0,\qquad
          \int \cos(t\sqrt x)\,d\nu(x)=\int d\nu,\qquad 0\le t\le d/v .
\]
为明确端点，先得严格小于，再由有界收敛取等号。
此处只需交叉测度的等式，未假定有限格波方程已有严格传播锥。

取 \(L=d/v\)，定义
\[
 \psi(u)=\frac{-\cos(\sqrt{\pi^2+u^2})}{1+4u^2/(3\pi^2)}
     =\frac{3\pi}{2}\int_0^1\cos(\pi w/2)
                              \cos(w\sqrt{\pi^2+u^2})\,dw .         \tag{N46}
\]
右式由两个余弦的乘积积分直接得到。它是
\(\cos(wu),\ 0\le w\le1\) 的有限有号测度平均，总质量为 \(\psi(0)=1\)。
确实 \(C(t)=\cos(t\sqrt{\pi^2+u^2})\) 满足
\[
 C(t)=\cos(tu)-\pi^2\int_0^t\int_0^{t-b}\cos(zu) C(b)\,dz\,db.
\]
展开迭代，余弦乘法使第 \(j\) 项的支持不超过 \(t\)，总变差至多
\((\pi t)^{2j}/(2j)!\)。故 (N46) 可以逐项使用交叉测度等式。
又 \(|\psi(L\sqrt x)|^2\le(1+T_s x)^{-2}\)，故
\[
 \left|\int d\nu\right|^2
    =\left|\int\psi(L\sqrt x)\,d\nu\right|^2
    \le \left(\lim \frac q{V_3}\right)\int (1+T_s x)^{-2}\,d\mu.
\]
若 \(q/V_3\to0\)，用 \(S_s\le q\) 即可。否则代入 (N44)。
\((1+T_s x)^{-2}\) 在紧化半轴连续，任意子列都可这样抽取，得 (N43)。

## 4　把非阿贝尔面更新放进后验

以下取 [ANCHOR](ANCHOR.md) 的紧单李代数，\(\beta\to\infty\)，
并用 [矩形上端 (Q1)](../../2026-12-12/physical-axis84/RECTANGLE.md)
或假定 \(S_{\tau/2}/V_3\) 一致有界，非对齐时取向上整步。
将全梯度按锚与非锚分块，记 \(J\) 为非锚边集。
在所有锚边上仍用单位矩阵。在 \(J\) 上取该页的
\(P=I-(I-H/41)^{b_\beta}\)，其中每个 \(H\) 固定当前锚值构造。
用
\[
                    M_y=D^*\operatorname{diag}(I_{\rm anchor},P)D
\]
替换 \(A_y\)，仍为 (N43) 的有效上端，且
\[
 \frac1{V_3}
 \left|\left\|(1+tM_y)^{-1}f\right\|_*^2
             -\left\|(1+t A_y)^{-1}f\right\|_*^2\right|
             \le C_\tau(\beta^{-1}+a)^{1/2},\qquad t>0 .           \tag{N47}
\]
按本页第一节，\({\cal R}\) 所需的是 \(t=T_s/a^2\)。
这个 \(M_y\) 在非锚边使用一套单基点面微分与锚上的散度，
系数作用范围在生产参数下的物理长度趋零。

核对 (N47)。在 (N37) 的 Sobolev 步固定当前锚，所有局部密度仍为原条件 Wilson 密度。
作高导数归纳时，把 \(N_l\) 改为对长度 \(l-1\) 的非锚标号串 \(I\subset J\)
求和 \(\sum_I\|D D_I v\|^2\)，最左边的 \(D\) 取**全部**边。
恒等式用 \(\sum_I\langle D_I v,A_y D_I v\rangle\)。
在 \([A_y,D_I]\) 中，报告势的漂移只在锚上作用，与每个非锚导数对易。
展开原作用的交换子，若被换入的指标属于锚，它与其余非锚导数对易，可移至最左端。
故同一归纳控制全部所需项，体积、\(r,y\) 仍一致。
取全梯度作对偶时，锚上逆度量为一，可直接由 \(\langle v,A_y v\rangle\) 支付。
于是 (N38)、(N39) 在此仍成立。
(N40) 也成立，条件期望改为给定报告后的整圆，左右片预测仍可作为外部近似。
只用 \(b=1\) 便得正收缩
\(B=(1+tM_y)^{-1}-(1+tA_y)^{-1}\) 满足
\(\|B f\|_*^2\le\langle f,B f\rangle_*\le C_\tau V_3(\beta^{-1}+a)\)。
二范数平方之差用一次 Cauchy 即证 (N47)。

也可在非锚边上取 [DYNAMICS](DYNAMICS.md) 的 \(M_\eta\) 局部矩阵。
每根非锚边有至少四个非锚平行伙伴可选。
同一交换论证只需到 \(l=2\)，或使用恒等式
\[
 \Re\langle A_J v,A_{\rm anchor} v\rangle
   =\sum_{i\in J,j\notin J}\|D_iD_j v\|^2+
         \Re E\!\sum_{i\in J,j\notin J}
                   \langle D_i v,(\nabla^2_{ij} S)D_j v\rangle
   \ge -C\langle v,A_yv\rangle .
\]
于是 \(\|A_Jv\|^2\le\|A_yv\|^2+C\langle v,A_yv\rangle\)，
(N8) 的 \(h_0\) 只需增加固定量，(N9) 给 (N47) 右侧可换成 \(C_\tau\eta\)
当 \(t\ge1,\ 0<\eta\le1\)。可取 \(\eta=1/\beta\)。
这套系数只读固定数目的邻面，对任何无中心非零紧李代数有效。
两种更新都在锚上保留完整的后验扩散，不能自行将其改回固定真值。
