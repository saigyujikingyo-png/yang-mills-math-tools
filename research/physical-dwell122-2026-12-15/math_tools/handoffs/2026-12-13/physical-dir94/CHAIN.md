# 有偏随机游走的离开时间给出多段桥权

## 1　一个有限时间窗的条件

沿用 [四片判据](FOUR.md) 的网点与 [STATIC](STATIC.md) 的真实更新。取固定 \(n\ge2\)，在连续 \(n+2\) 张片中给定两端 \(b\)，有标记时再给总标记。内部只保留 \(n\) 张片和各段标记。其密度是 (D6) 的直接延长。\(Q_i=1-E_i\) 重新抽取第 \(i\) 张内片和相邻两段的标记，固定所有别的记录和相邻两标记之和。外框一律在原圆边缘下平均。

给无量纲参数 \(m>0\)，令
\[
 p=\frac1{1+e^{-2m}},\quad q=1-p,\quad r_*=\frac qp,\quad
 w_i-pw_{i-1}-qw_{i+1}=1,\quad w_0=w_{n+1}=0 .                     \tag{D18}
\]
这就是从 \(i\) 出发，每步以 \(p,q\) 向左右走，第一次到达 \(0,n+1\) 的期望步数。可直接用
\[
 w_i=\frac1{p-q}\left(i-(n+1)\frac{(p/q)^i-1}{(p/q)^{n+1}-1}\right).
\]
各内点 \(w_i>1\)，离散二阶差严格负。反向权为 \(w^-_i=w_{n+1-i}\)，正向记作 \(w^+=w\)。写
\[
 B_j(v)=\sum_{i=1}^n v_i Q_{j+i} ,
\]
\(j\) 为左端点下标。只要求下面一个中间窗消失，两种朝向都要检查
\[
 \boxed{\displaystyle
    \max_{j,\pm} E_b \sup_{|h|\le1}
       \left(\langle h,B_j(w^\pm)h\rangle_b
                            -\|B_j(w^\pm)h\|_{2,b}^2\right)\longrightarrow0 .} \tag{D19}
\]
先固定 \(n,\ell,m\)，极限同 (D9)。在对称网格上可用整体时间反射省去一个朝向。与 (D11) 一样，(D19) 等同每个紧区间 \(J\subset(0,1)\) 上的有界输入投影趋零。这里 \(B_j\) 是有界算子，固定次数的多项式给一致幅界。同样允许零端聚积。若给了真正的条件 Poincaré 下端 \(B_j\ge1\) 于常数外，就已满足该条件。

**结论。** 在所列原输入下，
\[
                   \text{(D19)}\quad\Longrightarrow\quad
                    \inf_\xi\Delta_\xi\ge m/\ell .                \tag{D20}
\]
这是一个只沿时间取有限窗的条件归约，另外三轴保留当前空间 \(R^3\)。对有质量的实自由 Gaussian 链，取真实质量乘 \(\ell\) 作 \(m\)，(D19) 恰在首正根取等，见 [EXAMPLES](EXAMPLES.md)。通用权在 \(m\downarrow0\) 时为 \(i(n+1-i)\)，但证明正指数要用非零的偏置。

## 2　为何只需内片

先在全三维空间的整段上重抽，给所有外部，再给总标记。对每条基本弧，另置投影 \(R_k\)，给定该段两片与标记，只重抽段内的原边。各 \(R_k\) 对易，也与所有窗内的 \(E_i\) 对易。若该段在双段重抽内，塔式法则给 \(R_kE_i=E_iR_k=E_i\)。否则两开弧分离，按条件独立对易。于是可按共同的零、一分量正交分解。只要某个 \(R_k\) 为零，有至少一个窗内 \(Q_i\) 在这部分等于一，\(B_j(w^\pm)\ge w^\pm_{i-j}>1\)，对 (D19) 的括号贡献非正。全一部分是片和标记的函数，条件期望不增幅界。因此 (D19) 也给整圆上任意幅度一致有界输入的同一上端。

按 [FOUR §3](FOUR.md) 对固定盒和待估两端生成极限 Hilbert 空间。下文在此空间工作，所有 \(Q_i\) 都是正交投影，非相邻乘积非负，有
\[
    B_j(v)^2\ge B_j(v)\qquad
       \big(v\ \text{为 }w^+,w^-\text{ 的任意凸组合}\big).        \tag{D21}
\]
事实上两个端点算子由 (D19) 满足该式，因权均严格正，其核均为同一个 \(\bigcap_{i=1}^n\ker Q_{j+i}\)。在该核的正交补上两个端点算子由谱定理都至少是一，取凸组合后再平方即得。直接对平方取凸组合的方向会反过来。

## 3　偏置对应的局部余量

对任意实 \(\theta\)，设 \(t_i=e^{-\theta i}v_i\)，窗外取零，
\[
 c_d=\sum_i t_i t_{i+d},\qquad
 {\cal E}(\theta,v)=\sum_{i=1}^n e^{-2\theta i}v_i-c_0+
                                                \frac{c_1}{\cosh\theta}.
\]
若 \(0<\theta<m,\ r=e^{-2\theta}\)，由 (D18) 得
\[
       {\cal E}(\theta,w^+)
       =\frac{(1-r)(pr-q)}{1+r}\sum_{i=1}^{n-1}r^i w_i w_{i+1}>0 . \tag{D22}
\]
将 \(w_i-w_i^2=-w_i(p w_{i-1}+q w_{i+1})\) 代入，系数恰是
\(2r/(1+r)-pr-q\)。负 \(\theta\) 用反向权，相差一个正的共同因子。两个余量在 \(\theta=0\) 都等于零。但
\[
             {\cal E}(0,(w^++w^-)/2)>0 .                            \tag{D23}
\]
因为被减去的二次型是带零边界的 \(\sum_i(v_i-v_{i-1})^2/2\)，严格正定，而 \(w^+\ne w^-\)。后者也从离散方程及 \(n\ge2\) 得到。

固定 \(0<\mu<m\)。由 (D22)、(D23)，可取分段线性连续的权 \(v(\theta)\)，在 \(|\theta|\le\mu\) 有 \({\cal E}\ge\delta>0\)。具体在零点用两权平均，在足够近的正负小邻域内线性过渡到相应一侧，余处用该侧的权即可。可行性由 \({\cal E}\) 关于权为凹函数，因为 \(c_0-\operatorname{sech}(\theta)c_1\) 正定。所有 \(c_1\) 有严格正的共同下界。此外
\[
                      0\le c_d\le c_1\qquad (d\ge1).              \tag{D24}
\]
权 \(v\) 正且离散凹，故为对数凹，乘几何数列后仍为对数凹。序列 \(t_i\) 的任意两个上水平集是嵌套整数区间。一者向右移 \(d\ge0\) 后，交点数随 \(d\) 非增。对两重水平集积分，得 (D24)。

## 4　圆上指数权的拼接

写 \(H=\sum_iQ_i,\ X_i=Q_i u,\ z_i=\|X_i\|^2,\ M_{il}=\Re\langle X_i,X_l\rangle\)。非相邻 \(M_{il}\ge0\)，且总有 \(|M_{il}|\le\sqrt{z_i z_l}\)。对圆上任意非空下标集 \(S\)，令
\[
     \log\eta_i=\frac{2\mu}{2J+1}\sum_{k=-J}^J
                      \operatorname{dist}(i+k,S),\qquad
     \theta_i=\tfrac12(\log\eta_{i+1}-\log\eta_i).
\]
\(J\) 为固定大整数。于是 \(|\theta_i|\le\mu\)，相邻 \(\theta\) 之差为 \(O(1/J)\)，
\(\eta_i\asymp_{J,\mu}e^{2\mu\operatorname{dist}(i,S)}\)。以下只用 \(N_R>2n+2\)。

断言有与 \(R,S\) 无关的 \(\gamma>0\)，使
\[
           \sum_i\eta_i\Re\langle X_i,Hu\rangle
                              \ \ge\ \gamma\sum_i\eta_i z_i .      \tag{D25}
\]
先给每个 \(j\) 的 (D21) 乘以
\(a_j=\eta_j\cosh\theta_j/c_1(\theta_j,v(\theta_j))\)，对 \(u\) 取二次型并相加。所得非负量记作 \(P\)。比较 (D25) 左边和 \(P\) 的系数。对角项的系数以 \(z_i\) 计，无序对按 \(2M_{i,i+d}\) 计。先在 \(i\) 的 \(n\) 步邻域暂用
\(\eta_l=\eta_i e^{2\theta_i(l-i)}\)，其它参量也固定在 \(\theta_i\)。此时两列系数如下。

| 项 | (D25) 左边 | \(P\) |
|---|---|---|
| \(z_i\) | \(\eta_i\) | \(\eta_i(\cosh\theta_i/c_1)(c_0-\sum_k e^{-2\theta_i k}v_k)\) |
| \(2M_{i,i+d},\ 1\le d<n\) | \(\sqrt{\eta_i\eta_{i+d}}\cosh(d\theta_i)\) | \(\sqrt{\eta_i\eta_{i+d}}\,\cosh(\theta_i)c_d/c_1\) |

表中和式由 \(k=i-j\) 直接展开。对角差是 \(\eta_i(\cosh\theta_i/c_1){\cal E}\)，至少 \(c\eta_i\)。距离一处相等。距离二至 \(n-1\) 由 (D24) 和 \(M_{il}\ge0\) 得非负贡献，距离再远的项只在左边出现且非负。

换回真实的 \(\eta\) 和各处自己的权，每个表项变化至多 \(C_{n,m,\mu}J^{-1}\eta_i\)。因为 \(|l-i|\le n\) 时 \(\log(\eta_l/\eta_i)-2\theta_i(l-i)=O_n(1/J)\)，其余函数在紧区间 Lipschitz，邻近权比也有统一上端。用 \(|M_{il}|\le(z_i+z_l)/2\)，总费用至多 \(C'J^{-1}\sum_i\eta_i z_i\)。取固定充分大的 \(J\) 即证 (D25)。在反侧最高处也作此平滑，因而没有另付一个乘着最大指数的拼缝余项。

## 5　消去零空间并回传

在 (D25) 先取 \(S\) 为全圆，即 \(H^2\ge\gamma H\)。对 [FOUR §4](FOUR.md) 的 \(f\)，由 (D15) 可取 \(u=H^{-1}f\)。现在取 \(S\) 为其可能碰到的双段下标。用
\[
 \sum_i\eta_i\Re\langle X_i,f\rangle
       \le \left(\sum_i\eta_i z_i\right)^{1/2}
                \left(\sum_{i\in S}\eta_i\|Q_i f\|^2\right)^{1/2}
\]
可得 \(\sum_i\eta_i z_i\le C|S|\|f\|^2\)。另一端支架 \(T\) 给
\[
        |\langle g,f\rangle|
        \le C \sqrt{|S|\,|T|}\, e^{-\mu\operatorname{dist}(S,T)}
                                                    \|g\|\|f\| .    \tag{D26}
\]
常数可依赖 \(n,m,\mu\)，不依赖 \(R\) 和两支架位置。用 (D17) 后令 \(\mu\uparrow m\)，得 (D20)。整段论证用标量条件重抽及一个 \(n\) 点窗的中间谱排除。未使用一形式全隙、逐外框最坏下界或无标记与有标记链之间的速度比较。
