# 更远的负窗保留二次指数的原热概率

沿 [主文](Transfer.md) 的同一只下穿原峰，仍先固定 \(m\)。在原 \(T,\ x=1\) 的同一组换轴指数上，对每个
\[
          \sqrt{L\log L}\le R\le c_m L/\log L
\]
有至少 \(c_m R\) 只互不交的半开宽一窗，各满足
\[
 \boxed{
    J\subset[-C_mL,-BL-c_mR],\quad
    p(J)\ge\exp(-C_m R^2/L),\quad
    \#J\ge X^{1+B}\exp(c_mR).
 }                                                               \tag{R1}
\]
这里 \(B-D=O_m(L^{-1/2})\) 需采用 [Heat (15)](Heat.md)。不调用两向压强可取 \(B=D\)。这段中 \(R^2/L=o(R)\)，将 [Windows (2)](Audit.md) 的原概率代价从线性指数降至二次指数除以 \(L\)。主文 (SA1) 在左端给更高的逐窗原概率。对照一的二项谱说明 \(R^2/L\) 的量级在标量模型下不能再降。

若另有 \(C_\perp-(E_p\mu)^2=O_m(L)\)，对
\[
          A_m\sqrt L\le R\le c_m L/\log L
\]
同样数目的窗可要求
\[
       c_m R\le -\mu-BL\le C_m R\quad(\mu\in J),\qquad
       p(J)\ge c_m L^{-1/2}\exp(-C_m R^2/L),                       \tag{R2}
\]
逐窗计重仍同 (R1)。下文的 \(A_m\) 为足够大的固定数。不同 \(R\) 可取不同批次，不要求这些批次相互不交。

## 一　把平滑核尾部再压低

在稍宽的固定负紧带内用 [Near N3](Near.md)，将频域半径再缩小。对所有 \(|v|\le3\rho\) 均有竖段界
\[
       |e^{-ibw}\Phi(b)|\le C e^{-cTy},\qquad
        b=v+iy,\quad 0\le y\le\gamma v^2 .                       \tag{R3}
\]
这是 [Negative L9](Negative.md) 端点屏障的同一证明。对每个非零 \(v\) 将端点换成 \(v\)，矩形高和半宽取 \(\gamma v^2\)。各横坐标与 \(v\) 的比在 \([9/10,11/10]\)，故可用 \(2\gamma\) 版 L9 及同一调和屏障。\(v=0\) 只有一个点。弧上的高斯界也在此频段。

先取 [W7](Spread.md) 的 \(K_k\)，其傅里叶权为 \(B_k=b_k*b_k\)，稍后取 \(1\le k\le T\)。取一个大常数 \(C_1\)，记
\[
 M=\lceil\log_2(2C_1 k+8)\rceil,\qquad
 q_j=\left\lfloor\epsilon\,2^j/(M+1)\right\rfloor,\qquad
 G_k(z)=\prod_{j=0}^M
   \left(\frac{\sin(2^{-j}z)}{2^{-j}z}\right)^{2q_j}.
\]
固定 \(0<2\epsilon<\rho/2\)。\(G_k\) 是若干独立均匀变量之和的特征函数，总频率支撑不超过 \(2\sum q_j 2^{-j}\le2\epsilon\)。它非负、至多一，在 \(|z|\le1\) 上有统一正下端。若 \(1\le |z|\le C_1 k+2\)，取 \(j=\lfloor\log_2|z|\rfloor\)，该因子的基底模至多 \(\sin 1<1\)，且 \(q_j\ge\epsilon|z|/[2(M+1)]-1\)。因此 \(\widetilde K_k=K_k G_k\) 满足
\[
\begin{aligned}
 \widetilde K_k(z)&\ge c>0\quad (|z|\le1),\\
 0\le\widetilde K_k(z)&\le C(1+z^2)^{-1}e^{-c_0|z|/(M+1)}
                          &&(|z|\le C_1 k+2),\\
 0\le\widetilde K_k(z)&\le(C k/|z|)^{2k} &&(z\ne0).
\end{aligned}                                                     \tag{R4}
\]

令 \(f(w)=\int\widetilde K_k(\mu-w)\,dp\)。仍有
\[
              |f^{(k)}(w)|\le T^{-1/2}(C k/T)^{k/2}.             \tag{R5}
\]
为核对新折点，先对 \(G_k\) 的频率概率条件化，固定 \(|\tau|\le2\epsilon\)。只须估
\[
 \int_{\tau-2\rho}^{\tau+2\rho}
             (-ib)^k B_k(b-\tau)e^{-ibw}\Phi(b)\,db.
\]
沿 \(b=\tau\) 分两段移路。两外端的权各有 \(2k+3\) 阶零。中间竖段须取两个延拓之差。写 \(Q\) 为 \(b_k\) 内段的多项式，则
\[
 B_k^+(z)-B_k^-(z)=-
   \left(\int_{-\rho}^{z-\rho}+\int_{\rho}^{z+\rho}\right)
                    Q(u)Q(z-u)\,du .
\]
每个积分路径上，两因子分别离一对相反端点至多 \(|z|\)，由 W7 的因式分解，差的模至多 \(C^k |z|^{2k+3}\)。故 (R3) 将三处竖段之和压至 \(C^k(2k+3)!/(cT)^{2k+4}\)。弧上用 \(C^k\int |v|^k e^{-cT v^2}\,dv\)，由 \(k\le T\) 得 (R5)，常数与 \(\tau\) 及 \(G_k\) 因子数无关。再平均 \(\tau\)。未将分段延拓当成一只整函数。

## 二　多项式的局部增长

**引理。** 长为 \(R\) 的实区间上，非零多项式 \(P\) 次数至多 \(k\)，\(k\ge1\)。删掉至多 \(R/16\) 长度后，余下各点 \(w\) 对所有实 \(u\) 满足
\[
          |P(w+u)|\le |P(w)|\exp(C k |u|/R).                     \tag{R6}
\]
以下给出所用弱型估计的证明，避免用逐根绝对求和损失一份 \(\log k\)。

可将全部复根反射至闭下半平面而不改实轴模。记根为 \(z_j=a_j-i b_j,\ b_j\ge0\)，带重数的投影测度 \(\nu=\sum\delta_{a_j}\)。对任一根子集 \(\mathcal A\) 写 \(F(z)=\sum_{j\in\mathcal A}1/(z-z_j)\)。对 \(\lambda>0\) 有
\[
 \left|\{x:|F(x)|>\lambda\}\right|\le C|\mathcal A|/\lambda .     \tag{R7}
\]
确实在上半平面 \(1+iF/\lambda\) 实部至少一，故主值对数全纯，实部非负且至少为 \(\tfrac12\log(1+|F|^2/\lambda^2)\)。沿任意高 \(y>0\) 的水平线和其上大半圆积分。由无穷远展开 \(i|\mathcal A|/(\lambda z)+O(|z|^{-2})\)，水平线上该对数实部积分为 \(\pi|\mathcal A|/\lambda\)。令 \(y\downarrow0\) 用 Fatou 即得 (R7)。

对有限正测度 \(\sigma\) 置 \(\mathcal M\sigma(x)=\sup_{d>0}\sigma([x-d,x+d])/(2d)\)。有 \(|\{\mathcal M\sigma>\lambda\}|\le3\sigma(\mathbb R)/\lambda\)。对任一紧子集先取有限个超过门槛的中心区间的内部覆盖，从长到短选互不交者，其各自三倍可覆盖全部。再取紧子集上确界。令 \(E\) 为全体根的 \(F\) 在 (R7) 的坏集，删去
\[
 \{\mathcal M\nu>\lambda\}\ \cup\
 \{\mathcal M(\mathbf1_E\,dx)>1/4\}.
\]
取 \(\lambda=C_* k/R\)，\(C_*\) 足够大，总损失至多 \(R/16\)。余点 \(w\) 满足 \(\nu([w-d,w+d])\le2\lambda d\)。并且对每个 \(d>0\)，
\[
       \left|\sum_{|a_j-w|>d}\frac1{w-z_j}\right|\le C\lambda .
                                                                    \tag{R8}
\]
事实上在 \([w-d/2,w+d/2]\) 中，至少 \(3/4\) 比例不在 \(E\)。对 \(|a_j-w|\le d\) 的至多 \(2\lambda d\) 个近根另用 (R7)，取阈值 \(C'\lambda\) 使坏集长度至多 \(d/4\)。选一点同时满足两界，远根和在该点至多 \((1+C')\lambda\)。移回 \(w\) 时差至多 \(C d\sum_{|a_j-w|>d}|a_j-w|^{-2}\le C''\lambda\)，末式用二进外壳和 \(\mathcal M\nu\) 上端。得 (R8)。

对 \(u\ne0\)，按 \(|a_j-w|\le2|u|\) 和其余分解 \(\log|P(w+u)/P(w)|\)。近根以 \(\log(1+|u|/|w-a_j|)\) 上控，内壳求和至多 \(C\lambda |u|\sum_{l\ge0}(l+1)2^{-l}\)。远根展开的一次项由 (R8) 给 \(C\lambda |u|\)，余项至多 \(C|u|^2\sum_{\rm far}|a_j-w|^{-2}\le C'\lambda |u|\)。引理得证。若只用逐根倒距离之和，在恰当删除后也可得 \(C k\log(k+1)/R\) 的率，对应下文 \(R\le c_m L/(\log L)^2\) 的较短版。

## 三　还原同一张真谱的整格

先证 (R1)。由 [主文 (SA1)](Transfer.md) 取一只格中心 \(w_0\)，使
\[
  -C_m L\le w_0\le -BL,\qquad p(J_0)\ge c_m H/L^2,\quad H=\sqrt{L\log L}.
\]
取充分大的固定 \(A>0\)，令 \(k=\lceil A R^2/T\rceil\)，扩大固定负紧带使 \(I=[w_0-R,w_0]\) 及两端各一小比例余量均在带中。因 \(R\ge H,\ T\sim mL\)，可取 \(A\) 使 \(k\ge\log T\)。另一端 \(R\le c_m L/\log L\) 给 \(k=o(T)\)。把 \(f\) 在 \(w_0\) 展至 \(k-1\) 次，令多项式为 \(P\)。由 (R5) 并增大 \(A\)，
\[
 \|P-f\|_I\le T^{-1/2}(C R/\sqrt{Tk})^k\le T^{-1/2}e^{-30 k}.
\]
由 (R4)，\(P(w_0)=f(w_0)\ge T^{-2}\ge e^{-2k}\) 对足够晚的层成立。取 \(\lambda=e^{-10k}\)。若左半段内 \(P<\lambda\) 的长度至少 \(R/4\)，按主文 (SA3) 的插值法得 \(P(w_0)\le64^k\lambda<e^{-2k}\)，矛盾。因此左半段上 \(P\ge\lambda\) 的长度至少 \(R/4\)。

预先取 \(C_1\) 充分大，使距离 \(> C_1k\) 时 (R4) 的最后一行至多 \(e^{-20k}\)。再把 \(R\) 上端的固定系数 \(c_m>0\) 缩小，使
\[
            C k/R\le c_0/[4(M+1)] .                              \tag{R9}
\]
这里 \(C\) 是 (R6) 的常数。确实 \((M+1)k/R\le C_{A,C_1}\log(2T)(R/T+1/R)\)，且 \(\log(2T)/R=o(1)\)。在 \(P\ge\lambda\) 的上述点中，去掉 (R6) 损失的 \(R/16\) 及距 \(I\) 两端 \(C_1k+3\) 的点，后者长 \(o(R)\)。余点至少长 \(R/8\)，每个余点 \(w\) 满足
\[
     f(w)\ge\lambda/2,\qquad
     f(w+u)\le 3 f(w)\exp\!\big(c_0|u|/[4(M+1)]\big)
                    \quad (|u|\le C_1 k+2).
\]
对距离 \(w\) 至多 \(C_1k\) 的单位格，以格中心 \(w+u\) 的 (R4) 下端把格概率控为 \(C f(w+u)\)。乘 (R4) 中段的指数和平方尾，距离大于固定 \(C_2\) 的这些格总贡献至多
\[
          C f(w)\sum_{j\ge C_2-1}(1+j^2)^{-1}\le C' f(w)/C_2 .
\]
其余更远的点仅付 \(e^{-20k}\)。取足够大固定 \(C_2\)，故 \(p\{|\mu-w|\le C_2+2\}\ge f(w)/2\)。按主文的极大分隔组取至少 \(c_m R\) 只相异整格。它们都在 \([w_0-R-C_m,w_0-R/2+C_m]\)，每格原概率至少 \(c'_m e^{-10k}\ge e^{-C_m R^2/L}\)。位置和概率读出计重时，损失 \(O_m(R^2/L)=o(R)\)。即得 (R1)。

## 四　热容版的前因子

若 \(C_\perp-(E_p\mu)^2=O_m(L)\)，由 [热容版 (H1)](LocalHeat.md) 取 \(w_0\) 满足
\[
    c_m\sqrt L\le -w_0-BL\le C_m\sqrt L,\qquad
          p(J_0)\ge c_m/\sqrt T .
\]
仍取上一节的 \(k\)，现在 \(k\) 可以小于 \(\log T\)。由 \(R\ge A_m\sqrt L\)，可使 \(k\) 至少为任意给定固定大数。取 \(\lambda=T^{-1/2}e^{-10k}\)，则 \(P(w_0)\ge T^{-1/2}e^{-2k}\)，插值及 (R9) 均不受影响。

唯一需改的是最远尾界。在扩大后的固定负带内，L1 给每格概率至多 \(C_m/\sqrt T\)，与 (R4) 求和后得
\[
 \int_{\{|\mu-w|>C_1k\}\cap\text{扩大带}}
                \widetilde K_k(\mu-w)\,dp
     \le\frac{C_m}{\sqrt T}\sum_{j\ge C_1k-2}(Ck/j)^{2k}
     \le T^{-1/2}e^{-20k}
\]
其中已将 \(C_1\) 取足够大。扩大带外的距离至少 \(cT\)，付 \((C k/T)^{2k}=o(T^{-1/2}e^{-20k})\) 一致成立。对 \(k\le\sqrt T\) 用 \(C k/T\le C/\sqrt T\)，对更大 \(k\) 用 \(k/T=o(1)\) 即可。于是同一取格法给 (R2)。计重另损失 \(\tfrac12\log L=o(R)\)。这一版对 \(R/\sqrt L\) 为足够大固定值时仍给常数比例的原热概率。

## 五　量词及极限

各次扩大固定带在取频域半径前完成，带宽只需依赖 \(m\) 和当前子列。所需 \(w_0\) 与 \(R\) 可由该子列先给出的 (SA1) 或 (H1) 选取。若无统一常数，取使下端常数及 \(R\) 上端系数为 \(1/n\)、费用常数及 (R2) 下截系数为 \(n\) 的反例列。每条反例列的上述子列已有固定正常数，矛盾。各个 \(R\) 只用于实表的窗选择，回原格时仍先固定所需的有限批整格与余量，沿 [审计第五节](TransferAudit.md) 的限序。核的复延拓未在原场上生成复概率，也没有给指定动量扇区下端。
