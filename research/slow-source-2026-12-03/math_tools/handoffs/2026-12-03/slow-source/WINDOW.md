# 同一带源慢窗在 T 与 K 之间的双向比较

2026 年 12 月 3 日。沿用 [9ba25fd6 的电表示投影](../../../../scalar/shear_collective_cut.md)及[同一个带源臂](../collective-cut/DYNAMICS.md)。压缩算子不必和 T 对易，也不要求截断前后有相同的低能本征向量。

## 1. 原空弧替换的检查

设时间周期 N，原转移 \(T\ge0\)，保留矩阵 \(0\le K\le T\)。记
\[
 Z=\operatorname{Tr}T^N,\qquad
 \varepsilon=\|T-K\|_N/\|T\|_N,\quad M=\|F\|_\infty .
\]
下标为 Schatten 指数。两条带源臂为 \(B,B^*\)，各长 d 步，令 \(n,m\ge1,\ n+m+2d=N\)。上游取 \(d=N/4\)。也可取任意 \(N/d\) 是偶整数的 d。原正核逐点给 \(|B|\le M T^d\)，这里绝对值只指核的模。展开 \(\operatorname{Tr}(B^*B)^{N/(2d)}\) 的全部路径得到
\(\|B\|_{N/d}\le M Z^{d/N}\)。无需 K 的核逐点非负。

令 \(H=T,K\)，两者都用原 Z。固定能差约定
\[
 \mu_H=\frac1Z\sum_{\eta_i,\eta_j>0}
   \eta_i^n\eta_j^m |B_{ij}^{H}|^2
   \delta_{a^{-1}\log(\eta_j/\eta_i)},\qquad S_H(r)=\mu_H((-\infty,r]).
\]
其中 \(\eta_i\) 与矩阵元分别取 H 自己的本征值和正交基。两侧余弧均严格为正，零本征值不入和。等能、反向、重根的整个矩阵块保留。总质量是 \(C_H(n)=Z^{-1}\operatorname{Tr}(H^n B H^m B^*)\)。范数为 N 的 \(n+m\) 个传播步及两个指数 \(N/d\) 的臂满足 Hölder 的倒数和为一。逐项望远镜给
\[
 |C_T(n)-C_K(n)|\le (n+m)\varepsilon M^2,\qquad
 0\le1-\operatorname{Tr}K^N/Z\le N\varepsilon.
\]
这证实上游空弧步骤。不得把 K 也直接塞进有插入的 B 内。总质量接近不能单独比较有跳跃的谱窗。

## 2. 新的复幂估计

设 \(D=\|T\|_N\)，\(1\le j\le N\)，\(u\in\mathbb R\)。在零空间上令纯虚幂为恒等，正实部的幂仍取零。对 \(j\ge2\) 有
\[
 \|K^{j+iu}-T^{j+iu}\|_{N/j}
   \le D^j (j+|u|)\varepsilon .                                       \tag{1}
\]
当 \(j=1\) 可把右边的括号连同 \(\varepsilon\) 换成 \(2\sqrt{\varepsilon}+|u|\varepsilon\)。

**中间一对半幂。** 在左 K、右 T 本征基之间，
\(K^{1/2}(K^{iu}-T^{iu})T^{1/2}\) 是对 \(K-T\) 逐元乘
\[
 \frac{\sqrt{xy}(x^{iu}-y^{iu})}{x-y}
 = iu\,\frac{\log(x/y)}{2\sinh(\log(x/y)/2)}
       \int_0^1 x^{iu t}y^{iu(1-t)}\,dt .
\]
对角按极限，零行和零列先压掉。中间实因子是概率特征函数
\[
 \frac{v}{2\sinh(v/2)}=\int_{\mathbb R}e^{iv s}\frac{\pi}{2\cosh^2(\pi s)}\,ds .
\]
令 \(z=e^{2\pi s}\) 后即 \(\int_0^\infty z^{iv/(2\pi)}(1+z)^{-2}dz\)，用 [Euler 积分](https://dlmf.nist.gov/5.12)及 [Gamma 反射公式](https://dlmf.nist.gov/5.5)得到。逐元乘法因此是左右酉乘的平均乘 \(iu\)。它在任意 Schatten 范数下费用至多 \(|u|\)，与矩阵大小和最小非零本征值无关。在无穷维先压到两组有限本征向量，再以 Schatten 极限通过。

**外部幂。** \(j\ge2\) 时把 \(H^{j+iu}\) 写成 \(H H^{iu}H^{j-1}\)。两个外因子按整数幂望远镜。中间差夹在 \(K^{1/2},T^{1/2}\) 之间，其余半幂按 Hölder 付费，即得 (1)。\(j=1\) 时两边各留半幂。由正平方根的单调性 \(X=\sqrt T-\sqrt K\ge0\)。将
\(T-K=X^2+X\sqrt K+\sqrt K X\)
乘 \(X^{2N-2}\) 取迹，两个交叉迹都非负。Hölder 即给 \(\|X\|_{2N}^2\le\|T-K\|_N\)，得到所述修正。

令 \(D_{n,m}=(n+m)\varepsilon+2\sqrt{\varepsilon}({\bf1}_{n=1}+{\bf1}_{m=1})\)。将 (1) 用于两个空弧，取特征函数 \(\widehat\mu(t)=\int e^{itE}\,d\mu\)，得到
\[
 |\widehat\mu_T(t)-\widehat\mu_K(t)|
 \le M^2\big(D_{n,m}+2\varepsilon |t|/a\big).                         \tag{2}
\]
尤其原物理能量单位必须付 \(1/a\)。

## 3. 留窄带，双向夹住原窗

取 \(r\ge0,\delta>0,R>0\)，\(w=R+r+\delta\)。有
\[
 \boxed{\ S_K(r)\ \le\ S_T(r+\delta)+M^2\left[
 e^{-aR}+\frac{3+2\log(2w/\delta)}{\pi}D_{n,m}
                 +\frac{8\varepsilon}{a\delta}\right].\ }              \tag{3}
\]
互换 T、K 同式，Z 仍固定。若用更高的正整数 \(j\le m\)，可把尾项加强至 \(e^{-jaR}\)。

证明时先对任一 H 使用
\(\int e^{-jaE}d\mu_H\le M^2\)。右弧减 j 步，左弧加 j 步，Hölder 同上。即使 \(j=m\)，和式只保留原正本征值，遗漏零空间的非负项不会影响上端。因此 \(E<-R\) 全部最多 \(M^2 e^{-jaR}\)。其余部分在 \([-R,r]\) 上用值为一的函数 f
\[
 f={\bf1}_{[-R-\delta/2,r+\delta/2]}*u*u,\qquad
 u=\text{区间 }[-\delta/4,\delta/4]\text{ 上的均匀概率密度}.
\]
函数介于零和一，支撑在 \([-R-\delta,r+\delta]\)。有
\[
 |\widehat f(t)|\le \min(w,2/|t|)\operatorname{sinc}^2(\delta t/4).
\]
在 \(2/w,4/\delta\) 分段，取 \(\operatorname{sinc}x=\sin(x)/x\)。于是
\((2\pi)^{-1}\int|\widehat f|\le[3+2\log(2w/\delta)]/\pi\)，
\((2\pi)^{-1}\int |t\widehat f|\le4/\delta\)，后式也由 \((u*u)(0)=2/\delta\) 直接得到。将 (2) 积分即得 (3)。

对原指定格族，用固定物理单位，\(R=(1+|\log a|)^2/a,\ \delta=a^p\)，任意固定 \(p>0\)。只要上游截断误差小于每个正格距幂，且 M 至多多项式增长，(3) 的加性费用仍小于每个正幂。它允许把**同一带源低能窗上端**从未压缩的真实 Wilson 作用转给 K，也允许反方向使用。不必先证明某个热圆真空概率下端。

**阈值原子。** 取 \(T=\operatorname{diag}(1,q),\ K=\operatorname{diag}(1,q-\xi)\)，\(0<\xi<q<1\)，\(B=|2\rangle\langle1|\)，\(a=1\)。在 \(r=-\log q\)，\(S_T(r)=q^n/(1+q^N)>0\)，\(S_K(r)=0\)，而 \(\varepsilon\to0\)。这是无窄带版本的严格反例。另一个障碍来自上游二态旁观因子，精确的 (3) 也不能排除两种谱中同时存在的任意慢跃迁。

## 4. 差分源在 K 中的反向预算

令 d 步臂中的前身 B₀ 长 \(d-h>0\)，差分臂为 \(B=B_0T^h-T^hB_0\)。须满足 \(\|B_0\|_{N/(d-h)}\le M_0 Z^{(d-h)/N}\)，例如 \(N/(d-h)\) 为偶整数且原插入有界。设 \(\bar B=B_0K^h-K^hB_0\)，仅替换臂中专门留空的 h 步。则
\[
 \|B-\bar B\|_{N/d}\le 2h\varepsilon M_0 Z^{d/N}.
\]
在慢窗内用 Hilbert–Schmidt 三角不等式，\(\sqrt{S_K^B(r)}\) 与 \(\sqrt{S_K^{\bar B}(r)}\) 的差至多 \(2h\varepsilon M_0\)。后者平方的各项恰为前身基准权 \(p^0_{ij}=\kappa_i^n\kappa_j^{m+2h}|(B_0)_{ij}|^2/Z\) 乘 \((1-x)^2\)，\(x=(\kappa_i/\kappa_j)^h\)。整个等能块消去，反向项仍要付。

取 \(J>1\) 为整数，\(2Jh<m+2h\)。\(x\ge1\) 时 \((x-1)^2\le (J-1)^{2J-2}x^{2J}/J^{2J}\)，\(e^{-ahr}\le x\le1\) 时直接用右端点差。于是
\[
 \sqrt{S_K^B(r)}
 \le 2h\varepsilon M_0+
 \sqrt{(1-e^{-ahr})^2 C_K^0(n)
        +\frac{(J-1)^{2J-2}}{J^{2J}}C_K^0(n+2Jh)} .                    \tag{4}
\]
式中 \(C_K^0\) 的总空长为 \(n+m+2h\)。对于固定物理差分与固定正参考时距，先按上游顺序过极限，再令 J 增长，正谱保证前身的真空配对不增。故反向和零差的迭代权重为零，正小窗有 \(O(r^2)\) 上端。任意小的正权仍可具有这个阶。对一般几何若需上述 B₀ 范数而指数不是偶整数，可另外证明，或直接用 [带源真场的平移估计](SOURCE.md)。

[复算入口](audit.py)含非交换、真零空间、非自伴臂和阈值原子对照。
