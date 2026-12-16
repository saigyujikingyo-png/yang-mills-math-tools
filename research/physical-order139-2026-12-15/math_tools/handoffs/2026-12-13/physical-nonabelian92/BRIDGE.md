# 普通对数热迹的精确乘积上端

这里处理真实普通时间圆。可在同一场上使用 [三张面对单边的动力学](DYNAMICS.md)，
每一距离用同一套自由边，无需为另一张目标片另加钉值。
下文先给有限格结论，再写传给物理上端仍缺的量。

## 1　只用一张锚片

固定原 Wilson 作用，保留所有时间键、Gauss 投影、全部中心扇区与重数。
令 \(K_v=(\mathsf T/\|\mathsf T\|)^{v/a}\)，\(S_v=\log\operatorname{Tr}K_v\)。
周期 \(s\) 及下面的各物理时间均为格距 \(a\) 的整数倍。普通时间圆上以 \(X_v\)
记时刻 \(v\) 的原空间整片，锚为 \(U=X_0\)。固定
\[
             0<t_1<\dots<t_l\le s/2,\qquad l\ge2 .
\]
空间形状任意，各轴至少三步。只使用同一只 \(s\) 圆的联合律。
将 \(U\) 用原矩阵实坐标嵌入有限维欧氏空间，取独立标准高斯 \(N\)，
对 \(r>0\) 生成 \(Y_r=\sqrt r\,U+N\)。给目标 \(X\)，写
\[
 f(X;r)= E[U\mid Y_r,X]-E[U\mid Y_r],\qquad
 \langle f,g\rangle_*=\tfrac12\int_0^\infty E\langle f(r),g(r)\rangle\,dr .
\]
置 \(f_i=f(X_{t_i};\,\cdot\,)\)。预测量只读 \(Y_r,X_{t_i}\)。一次抽得的原锚 \(U\)
在下文动力学中保持固定，预测者不据此额外读取隐藏的真 \(U\)。

在固定 \(U\) 的普通圆上作以下两种更新之一。取 [DYNAMICS (N5)](DYNAMICS.md) 的
\(B=M_\eta\) 或 \(B=A\)，预先选定 \(\eta>0\)。只要 \(B\preceq A\)，
也可用其它保真自伴 Markov 生成元。符号 \(B\) 取非负号。

* **更新其余全部边**，含所有时间键。时间位置在锚片上的空间边除外，
  各空间边至少有四张空间面可用，时间边六张电面都可用。
  取 [CUT (N11)](CUT.md) 的第三个 \(T\)。预测只读 \(Y_r\) 和一张整片，
  对非锚站点的局部规范变换不变，因为这类变换保持原律且不动 \(U,Y_r\)。
* **更新其余全部空间边**，在给定所有原时间键下进行，
  再按真实联合律对它们积分。用四张空间面及 (N11) 的第一个 \(T\)。
  该更新保留额外信息，得到的是另一份上端。

令
\[
 R_i(b)=
 \frac{\langle f_i,(1+T(b)B)^{-1} f_i\rangle_*}{\|f_i\|_*^2}
       \in[0,1].                                                    \tag{N15}
\]
分母零时取一。高斯种子在更新中固定。若 \(X'\) 与 \(X\) 是从同一平衡样本用
\(e^{-t B}\) 在一次均值 \(T(b)\) 的独立指数时刻得到的终点和起点，
则分子就是用同一预测函数在两端取内积再作同一积分。
也可在同一起点独立跑两次形状 \(1/2\)、尺度 \(T(b)\) 的 Gamma 时长，
得到分子的平方范数形式。人工时间以原格步的扩散率为单位。

每对相邻位置 \(i,i+1\) 独立分配正整数 \(b_i,c_i\)，使
\(b_i+c_i\le(t_{i+1}-t_i)/a\)。定义
\[
    q_i=\sqrt{R_i(b_i)R_{i+1}(c_i)},\qquad Q=\prod_{i=1}^{l-1}q_i .
\]
允许在任意位置跳过该项，改取 \(q_i=1\)。有限格上有
\[
 \boxed{\displaystyle S_s\ \le\
                    \frac{2Q^2}{1+Q^2}\, S_{t_1}\ \le Q S_{t_1}.}  \tag{N16}
\]
无任何加法误差。初端 \(S_{t_1}\) 是同一裸参数同一空间上长度 \(t_1\) 的普通圆的对数热迹，
只需一个上界。各 \(R_i\) 的定义始终在长度 \(s\) 的原圆上。
等距时取 \(b_i=c_i=b\)，乘积为
\(\sqrt{R_1(b)R_l(b)}\prod_{i=2}^{l-1}R_i(b)\)，每个内部位置按一次方计。

## 2　原整片的严格平方表示

对 \(X=X_{t_i}\) 或 \(X=(X_{t_i},X_{t_{i+1}})\)，有
\[
                            \|f(X;\cdot)\|_*^2=I(U:X).             \tag{N17}
\]
为自足起见，令 \(V_z=U+\sqrt z\,N,\ z>0\)，密度和条件密度满足欧氏热方程
\(\partial_z p=\Delta p/2\)。
由 \(U\) 紧支撑，在每个正紧 \(z\) 区间，密度、导数的高斯尾与对数的二次上端
可在 \(X\) 条件值上一致使用。微分熵并分部积分得
\[
   -\partial_z I(V_z:X)
   =\tfrac12 E|\nabla\log p_z(V_z\mid X)-\nabla\log p_z(V_z)|^2
   =\frac{E|E[U\mid V_z,X]-E[U\mid V_z]|^2}{2z^2}.
\]
交叉项用条件得分的平均等于边缘得分，末项直接求高斯导数。
当 \(z\to\infty\)，数据处理及拿 \(N(0,z I)\) 作参考给上端 \(E|U|^2/(2z)\)。
当 \(z\downarrow0\)，由数据处理和相对熵弱下半连续性趋于 \(I(U:X)\)，
后者在有限格上有限，因为分离片的联合密度严格正且连续。令 \(r=1/z\) 即得 (N17)。
不需要规定有限上限的噪声窗。若数值截断，仍要给未测积分的费用。

设 \(w=f((X_{t_i},X_{t_{i+1}});\,\cdot\,)\)。
在每个 \(r\) 固定时，\(f_i,f_{i+1}\) 都是 \(w\) 的正交投影，
所以
\[
        p_i+p_{i+1}=\langle w,f_i+f_{i+1}\rangle_* ,
        \qquad p_j=\|f_j\|_*^2 .
\]
固定 \(U,N\) 后，\(f_i,f_{i+1}\) 只读各自目标片。
对这两端使用 (N11)，再对全部外部变量及 \(r\) 一次 Cauchy 得
\[
 |\langle f_i,f_{i+1}\rangle_*|\le q_i\sqrt{p_i p_{i+1}}
                                    \le q_i(p_i+p_{i+1})/2 .
\]
若 \(p_i p_{i+1}=0\)，由下一节 \(p_j\ge S_s\ge0\) 可直接结束。
否则置 \(e_i=f_i/\sqrt{p_i}\)，
\(\tau_i=\langle e_i,e_{i+1}\rangle_*\)，故 \(|\tau_i|\le q_i\)。
把 \(w\) 和 \(e_{i+1}\) 分别分解到 \(e_i\) 及其正交补，得到
\[
  \sqrt{p_{i+1}}\le |\tau_i|\sqrt{p_i}
            +\sqrt{1-\tau_i^2}\sqrt{I(U:X_{t_i},X_{t_{i+1}})-p_i}.
\]
置 \(Q_i=\prod_{j=i}^{l-1}q_j,\ a_i=Q_i^2/(1+Q_i^2)\)，特别 \(a_l=1/2\)。
由 \(a_{i+1}^{-1}=q_i^2/a_i+(1-q_i^2)\)
及 Cauchy，得到
\[
 \boxed{\qquad a_{i+1}p_{i+1}\le
              a_i p_i+I(U:X_{t_i},X_{t_{i+1}})-p_i .\qquad}        \tag{N18}
\]
若某个 \(q_i=0\)，先用 \(q_i+\varepsilon\) 对零项增大上端，最后取极限。
这里保留了投影余量的完整系数，故末端可以得到乘积的平方。
这是 [第 91 轮预测投影](../physical-stein91/PREDICT.md) 的同一平方原理，
此处使用一套共同的真实全圆动力学，截断不因另一端也在更新而产生遗漏。

## 3　不等时间的求和

用 [原圆热量第 1 节](../physical-stein91/THERMAL.md) 记
\(\pi(x)=K_s(x,x)/\exp S_s\) 和
\[
 A(v)=E\log\frac{K_v(X_0,X_v)}{\sqrt{\pi(X_0)\pi(X_v)}}-S_s,
            \qquad 0<v<s .
\]
则 \(0\le A(v)\le S_v-S_s\)。下端是相对质量至多一的
\(\sqrt{\pi(x)\pi(y)}K_{s-v}(x,y)\) 的相对熵。上端以正定核的对角几何均值
控制 \(K_v(x,y)\)，再用 \(\pi\) 与 \(K_v(x,x)/\exp S_v\) 的相对熵。
从三段真核的乘积，令 \(d_i=t_{i+1}-t_i\)，得到
\[
 \begin{split}
 p_i &= S_s+A(t_i)+A(s-t_i),\\
 I(U:X_{t_i},X_{t_{i+1}})
     &=S_s+A(t_i)+A(s-t_{i+1})-A(s-d_i).
 \end{split}
\]
因此 (N18) 右端的联合信息减 \(p_i\) 恰为
\(A(s-t_{i+1})-A(s-t_i)-A(s-d_i)\)。
不等式逐段直接相加，后臂望远镜消去，得到
\[
 \frac12[S_s+A(t_l)-A(s-t_l)]+\sum_i A(s-d_i)
 \le a_1[S_s+A(t_1)]-(1-a_1) A(s-t_1)
 \le a_1 S_{t_1}.
\]
因 \(A\) 按 \(v\) 非增，\(A(t_l)\ge A(s-t_l)\)，即证 (N16)。
单调性见 [THERMAL 第 1 节](../physical-stein91/THERMAL.md) 的单步条件信息恒等式。
若 \(t_l=s/2\)，这一步连单调性也不需要。

## 4　可直接接到物理判据的量

沿同一原提取，\(s=2n\tau,\ t_i=i\tau,\ 1\le i\le n\)，取对齐的固定偶物理单位
\(\tau\ge2\) 且 \(b=\lfloor\tau/(2a)\rfloor\)。
令 \(J=-\sum_i\log q_i\)，\(V=R^3\) 为物理三体积。
[第 84 轮 (V5)](../../2026-12-12/physical-axis84/AREA.md) 给 \(S_\tau\le C_\tau V\)，故
\[
 \frac{S_s}V\le 2 C_\tau e^{-2J},\qquad
 \boxed{\quad \Delta_\xi\ge
    \limsup_{n\to\infty}\limsup_R\limsup_N \frac{J}{n\tau}.\quad}   \tag{N19}
\]
后式沿用 [原锥回传](../../2026-12-12/physical-cone83/CONE.md)。
例如若一列长圆上，内部至少 \(\zeta>0\) 比例的位置满足 \(R_i\le r<1\)，
便有 \(\Delta_\xi\ge \zeta\log(1/r)/\tau\)。
此处 \(a^2 T(b)\) 依次趋于 \((4/5)\tau^2/\pi^2\) 或 \(\tau^2/\pi^2\)，
对应第 1 节的两种自由边。限序内只需测一套更新，不能把不同参数或不同相的各次位置相乘。
(N9) 表明对固定 \(\eta>0\)，在相同自由边集上以 \(M_\eta\) 或 \(A\) 检查
\(1-R_i\) 的正比例条件彼此等价，常数明确，仍须实付其中一份。

另给只需对数多个位置的入口。取 \(s=2^j\tau,\ T_*=2^{23}s\) 为空间边长，
\[
 t_i=2^{i-1}\tau,\quad 1\le i\le j,\qquad
 b_i=c_i=\left\lfloor \frac{t_i}{2a}\right\rfloor .
\]
原调参不改。在每个固定 \(j\) 上按 [第 89 轮的辅助实表极限](../physical-real89/LIMIT.md) 取
\(\underline Q_j=\liminf_{p,N\to\infty}\prod_{i=1}^{j-1}q_i\)，
\(p\) 是原历史的物理体积标号。使用 [矩形上端 (Q1)](../../2026-12-12/physical-axis84/RECTANGLE.md) 得到
\[
 \boxed{\quad \liminf_{j\to\infty} 8^j \underline Q_j^2=0
                   \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .\quad}  \tag{N20}
\]
因为普通极限上 \(S(s;T_*^3)\le 2 C_\tau T_*^3\underline Q_j^2\)，
只需一处右端不超过 \(\log 2\)，即可接 [原显式线性判据](../physical-seed89/LINEAR.md)，
给 \(\Delta_\xi\ge3/(2^{19}s)\)。严格小于 \(1/\sqrt8\) 的几何平均上端已够。
常数 \(2^{23}\) 仅为沿用原显式证书，未作优化。
这里先按各个固定形状细化、扩原盒，只在所得**同一张表**上让 \(j\) 增大。

(N16) 在原格上无条件成立。(N19)、(N20) 的物理传递使用所列上游纸面推导。
尚未在生产参数上证明 \(J\) 有正线性下端或 \(8^j\underline Q_j^2\) 有所需下极限。
它们的无隙逆否是对普通原场人工动力学的必要限制。它们没有把人工扩散的谱当成物理质量。
