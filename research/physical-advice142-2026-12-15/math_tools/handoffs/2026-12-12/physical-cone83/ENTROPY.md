# 从同一圆上四分之一时距的读数到热谱

## 1　单圆比较

设 \(T\) 是原层转移，已包括两个 Gauss 投影。只用它在完整片的概率 Haar 空间中有实对称、连续、严格正的核，作为算子非负且为迹类。取物理长度 \(R\)，格步 \(a\)，\(n=R/a\)。取偶数 \(q\ge4\) 整除 \(n\)，在同一圆上相距 \(R/q\) 读两张完整片。定义
\[
 A=T^{n/q}/(\operatorname{Tr} T^n)^{1/q},\quad \rho=A^q,\quad
 p(x,y)=A(x,y)A^{q-1}(x,y),\quad \pi(x)=\rho(x,x).
\]
所有核及密度都相对原概率 Haar。正幂表示算子乘积，两个核在同一对坐标上的乘法是逐点的。记
\[
 \lambda_i=e^{-R E_i-S(R)}>0,\quad E_i=-a^{-1}\log(\lambda_i(T)/\|T\|),
 \quad S(R)=\log\operatorname{Tr}(T/\|T\|)^n,\quad
 \mathcal H=-\operatorname{Tr}\rho\log\rho .
\]
\(\lambda_i\) 是 \(\rho\) 的非零本征值，计重数。零谱方向全不参加求和。写 \(K_s=(T/\|T\|)^{s/a}\)，\(s=R/q\)，
\[
 h_v=\int p(x,y)\log\frac{K_v(x,y)}{\sqrt{\pi(x)\pi(y)}}\,dx\,dy,\qquad
 I_s=\int p\log\frac p{\pi\otimes\pi}.
\]
下面的界不需要知道 \(\|T\|\) 的数值。
\[
 \boxed{(1-2/q)(\mathcal H-S(R))=(1-2/q)R\sum_i\lambda_i E_i
       \ \le\ h_s-h_{R-s}\ \le\ I_s-S(R).}                         \tag{2}
\]
特别是 \(q=4\) 时
\(\mathcal H\le2I_{R/4}-S(R)\)，
\(R\sum_i\lambda_i E_i\le2(I_{R/4}-S(R))\)。
对同一 \(T\) 的周期插值，这里的平均能量就是 \(-S'(R)\)。若 \(q=2\)，左边系数为零，不能按同一式除回去。

**右端。** 有 \(I_s=h_s+h_{R-s}-S(R)\)。非负核
\(\sqrt{\pi(x)}K_s(x,y)\sqrt{\pi(y)}\) 的总质量至多一。相对它的 KL 非负给 \(h_{R-s}\ge S(R)\)，于是右端成立。

**左端。** 以下给一条只用标量三线引理的证明。令
\[
 A_z(x,y)=A(x,y)\exp\!\left(z\log\frac{\sqrt{p(x,y)}}{A(x,y)}\right),
 \qquad b=\tfrac12-\tfrac1q.
\]
在 \(\Re z=0\)，展开偶次闭圈
\(\operatorname{Tr}[(A_z^*A_z)^{q/2}]\)，逐因子取绝对值得到上端
\(\operatorname{Tr}A^q=1\)。在 \(\Re z=1\)，Hilbert–Schmidt 范数平方为一。取本征基 \(e_i\)，计算
\[
 f(z)=\sum_i \lambda_i^{1-1/q-bz}\langle e_i,A_z e_i\rangle .
\]
两条边界上分别用 Schatten 的 \(q,q/(q-1)\) 和 \(2,2\) 配对，得 \(|f|\le1\)。也可逐基向量用
\(\sum_i|\langle e_i,M e_i\rangle|^q\le\sum_i\langle e_i,(M^*M)^{q/2}e_i\rangle\)。
固定格紧性保证核对数有界。带内用 Hilbert–Schmidt 及 \(\sum_i\lambda_i=1\) 一致控制尾，\(z=0\) 附近可逐项微分。三线引理给实段 \(f(\theta)\le1=f(0)\)。对右导数得到
\[
 0\ge b\mathcal H+\int p\log(\sqrt p/A).
\]
最后 \(\int p\log(A/\sqrt p)=b S(R)+(h_s-h_{R-s})/2\)，得到 (2)。全过程允许各步的零空间随格改变。对物理时间轴，这条证明只在原格已有的整步上切开核。

## 2　同一判据的高能尾

在 \(p\) 下记信息密度为 \(i(x,y)=\log(p/\pi\pi')\)。在热谱按 \(\lambda\) 取样，令 \(Y=-\log\lambda_i\)。对任意 \(u>0\)，有
\[
 \Pr_\lambda(Y>u)
 \le 2^q\Pr_p(i>bu/2)+2^q e^{-bu/2}+4e^{-bu}.                      \tag{3}
\]
这是两个不同空间的概率比较，未把 \(Y\) 解释成某个格上的逐场函数。

**证明。** 置 \(a_1=A/\sqrt{\pi\pi'}\)，\(a_2=A^{q-1}/\sqrt{\pi\pi'}\)。
将 \(A=A_{\rm lo}+A_{\rm hi}\) 按 \(a_1\le e^{bu}\) 与否逐点切分。则
\[
 \|A_{\rm lo}\|_2^2\le e^{bu}\langle\sqrt\pi,A\sqrt\pi\rangle\le e^{bu},
 \qquad
 \|A_{\rm hi}\|_q^q\le\Pr_p(a_1>e^{bu}).
\]
后者在 \(q\) 个高核的闭圈中只保留第一处指示，取其余核的逐点上端。用 \(P\) 表示 \(Y>u\) 的谱投影，\(r=\operatorname{Tr}P\rho\)。有
\(\|P A^{q-1}\|_2^2\le e^{-2bu}r\)。
在 \(\operatorname{Tr}(P A^{q-1}A)\) 上分别用两种配对，得
\[
 r\le e^{-bu/2}\sqrt r + r^{1-1/q}\Pr_p(a_1>e^{bu})^{1/q}.
\]
右端有一项至少为 \(r/2\)。而
\(\Pr_p(a_2<e^{-bu/2})\le e^{-bu/2}\langle\sqrt\pi,A\sqrt\pi\rangle\)，
余处 \(a_1>e^{bu}\) 蕴含 \(i>bu/2\)。这就证明了 (3)。

## 3　可达性与限制

若将一份有限维对角谱用很小的严格正核扰动，两张片可以近乎直接读出本征标号，此时 \(I_s\to\mathcal H\)，而 \(S(R)\) 与 \(\mathcal H\) 可以不同。另一端，取 \(T\) 为公平二态、特征值 \(1,\gamma\)，做 \(M\) 次独立积。设 \(z=\gamma^n\ll1\)，则 \(S(R)=M\log(1+z)\)，
\(\mathcal H=S(R)+M z\log(1/z)/(1+z)\)。对径片的相关系数为 \(2\sqrt z/(1+z)\)，互信息仅 \(O(Mz)\)。取 \(z\sim1/M\)，便不能用对径互信息的常数倍控制 \(\mathcal H\)。四分之一时距保留了必要的额外信息。

有限格恒等式不保证这些量在 \(a\downarrow0\) 时有界。下一步须在同一方体证明 [换带估计](../physical-rg83/THEOREM.md)，并保留信息密度的上尾。
