# 九倍空间边长的双圆检验

## 1　同一测量，更短的充分倍率

保留 [HEIGHT §1](HEIGHT.md) 所列全部上游前提。四维普通全迹，所有扇区及其重数按同一裸作用计。在指定物理提取的一张第二层形状表上，空间立方边长 $T$，两周期为 $s,2s$。有

$$
 \boxed{\quad \frac{Z(2s)}{Z(s)^2}\ge\frac12,\qquad T/s\ge9
     \quad\Longrightarrow\quad T\Delta_\xi>0.00331
     \quad\text{对每个支撑相 }\xi .\quad}                              \tag{C1}
$$

这条条件推论的可复算部分是一个闭区间覆盖。第 85 轮 [WIDE (84)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md) 在同一个纯度下使用 150。[HEIGHT](HEIGHT.md) 的整数矩给 50，[FINE](FINE.md) 的两套程序独立核到 16。本页的额外输入全部由同一张实形状表的换轴恒等式产生，不另要求测量。未证明 9 是最小值。未测得四维生产轨迹的这个纯度下端。

本页用到的实形状结论为 [ANGLE (2)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md)、[COOL (8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/COOL.md)、[X4、X6](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/RECTANGLES.md) 和 [RANK (74)–(76)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md)。其中原支撑相到低能计数的方向有独立的 Wilson 假设。在抽象实形状表上单独接受换轴和角度，下面只交付对普通热谱的初值。

把 $T$ 置为 1。纯度随时间不减，可以只验 $M=9,\ r=1/M$。设 $u_j=e^{-rE_j(1,1,1)},\ x=u_2,\ x\in[x_0,x_1]$。由 [FINE §1](FINE.md) 取 $b\ge(1-\sqrt{x_0})^2$，用两端有理检查使 $\sum_{j\ge3}u_j\le b$。令 $q=7/4$。保留两个直接出口 first、first+tail。另有

$$
 q S_{1^3}(1/q)-S_{1^3}(1)
    \le U_q(x_1^{M/q})+q b^{M/q},\qquad U_q(z)=q\log(1+z)-\log(1+z^q).
                                                                    \tag{C2}
$$

$S$ 是去真空指数的对数热迹。因 $U_q$ 在 $[0,1]$ 递增，(C2) 保留了同一第二项在长圆的减号。右端严格小于 $U_q(e^{-3.892})$ 即经 X6 得 (C1)，因为普通分支临界值小于 3.88866，$q(3.892-3.88866)>.00331$。最后一格 $[1-2^{-20},1]$ 由 [HEIGHT (H4)](HEIGHT.md) 在 $\tau=7/8$ 直接收尾，见脚本 H4。

## 2　两项主谱，保留全部尾项的误差

余下各格统一取 $\tau=1$，在 [HEIGHT §2](HEIGHT.md) 的记号下
$$
 A(n)=\left(e^{\lambda_j(n)-n g(1)}\right)_j,\qquad
 p_j(A(i))=p_i(A(j))\quad(i,j>0).                                  \tag{C3}
$$
该恒等式对正实数成立，由交换 $i,j$ 后扣掉相同体积量得到。下文 $p_j$ 为幂和。令
$$
 v=x^M,\quad d_i=1-A_1(i),\quad d=d_2,\quad
 g(r)\le\gamma=\frac{\log\min(2,1+x_1+b)}{1-r^2}.
$$
用 $l\le v\le V$，常规取 $x_0^M,x_1^M$ 舍向外侧。定义
$$
 c_i=\min\left(\frac{i-r}{1-r},\frac{1-r}{i-r}\right),
 \qquad B_{i,j}=e^{j(1-c_i)\gamma} b^{M c_i j},\qquad B_i=B_{i,1}.
$$
实际只用 $i>r,\ c_i\le i,\ M c_i j\ge1$ 的项。ANGLE (2) 给
$\lambda_k(i)\le (1-c_i)g(r)+c_i\lambda_k(1)$，故 $\sum_{k>2}A_k(i)^j\le B_{i,j}$。由 (C3)
$$
 p_1(A(i))=1+v^i+\delta_i,\quad 0\le\delta_i\le B_1^i\quad(i\ge1).
$$
记 $s_i=\sum_{k>2}A_k(i)$，则 $A_2(i)=v^i+d_i+\delta_i-s_i$。所有封闭误差使用同一个 $s_i$。$d\le2g(1)\le2r\gamma$，且 $2d\le1-v^2+B_2$。先用 FINE §3 的两根矩多项式缩小 $d\le D$。该处第二个 $w$ 上端也可直接取二次方程正根
$$
 (w_++\sqrt{w_+^2+(8/3)(3\epsilon_4+A_4)/J(l)})/2 .
$$
不符合该节辅助前提时跳过相应收紧。后文的 $w$ 改用 $d(1-v^2-d)$，不包含 $e_2$ 的余项。

## 3　从 $d$ 到热的压力初值

取 $0<d\le1/100$，$g(1)\le200d/297$，这是由 $g(2)\le g(1)/2$ 得到。$d=0$ 时同一上端成立。令 $z\in(r,1), 1<n\le2$。用 $p_n(A(z))=p_z(A(n))$。置 $H=A_1(z)-1\ge0$，有 $A_2(z)\ge(v^z-H-B_z)_+$。左边取凸切线，右边取凹切线，并用 $0\le d_n\le d$，得到

$$
 \begin{split}
 1+v^{nz}+n(1-v^{z(n-1)})H-nv^{z(n-1)}B_z
 &\le p_n(A(z))=p_z(A(n))\\
 &\le 1+v^{nz}+z(v^{-n(1-z)}-1)d+
                   z v^{-n(1-z)}B_1^n+B_{n,z}.
 \end{split}                                                       \tag{C4}
$$

因此 $g(z)\le z g(1)+H$。用 $\ell=(1-z^2)^{-1}$、$b_0=p_{\rm sh}(\infty,1,1,1)$，由 FINE §4 的逐轴 X4 得
$$
                 b_0\le(1+\ell+\ell^2)g(z)/z .
$$
这允许在原立方上固定 $v$，只在压力换算的最后一步选辅助周期。

令 $S=1+x_1^M+b^M$。对 $X\ge1$，所有 $\mathbf L\in[1,X]^3$ 满足
$e^{S_{\mathbf L}(1)}\le S/(1-X^3 b_0)$，只在分母正时使用。以下任一项足够。

* $X=(7/4)\nu,\ \nu=1,2,3$，要求 $S/(1-X^3 b_0)<1+55^{-1/\nu}$。这是 FINE 的单项出口。
* $X=8m,\ 2\le m\le104$，要求 $S/(1-X^3 b_0)<K$，其中
$$
 C'_2 \big((K-1)/2\big)^{2(m-1)} K^3<3,\qquad
 C'_2=8^3\left[2^9 4^3 {54\choose 9}\right]^3.
$$
任意三个不同编号的首根归一权重的乘积至多 $((K-1)/2)^2$，因为最大项为 1，余下总和至多 $K-1$。冷却到 $m$ 后第三对称和乘以 $C'_2$ 小于 $1/2$。对整个 $[m,8m]^3$ 应用 RANK (75)–(76)，得 $\Delta_\xi\ge\log2/(2m)>.00331$。

程序取这些线性 $b_0$ 容许量的最大值，先乘 $99/100$ 留严格余量，再截到 $1/100$。由 (C4)，把 $v^{-n(1-z)},v^{z(n-1)}$ 分别取 $l,V$ 端的向上包围，倒求一个正有理数 $d_0$。只要 $d\le d_0$ 就结束。否则下面排除 $d\in[d_0,D]$。

## 4　两首项接近时

设 $A=1-v^2,C=1-v^3,w=d(A-d),f=1-A_1(3)$。凸性给 $f\le2d$。由 $p_2(A(3))=p_3(A(2))$ 及两根总质量，
$$
 \begin{split}
 e_2(A(3))&\ge v^3+\tfrac32(1+v^2)w-\tfrac32(V^2+D+B_1^2)^2 B_1^2,\\
 e_2(A(3))&\le v^3+f(C-f)+B_1^3+(V^3+2D+B_1^3)B_3 .
 \end{split}                                                       \tag{C5}
$$
第一式用 $p_3(A(2))\le (1-d)^3+(v^2+d+B_1^2)^3$。第二式用余根二项积和不超过余根总和乘尾和。记两式误差和为 $E$。

当 $B_2\le(1-V)/2,\ E<3l^3(1-V)^2/16$ 时有 $d<C/4$。否则由 $2d\le A+B_2$ 得 $w\ge(C/4)(A-C/4)$，这是因为 $2A-C\ge1-v$。又
$$
 \tfrac32(1+v^2)(A-C/4)-C
       =(1-v)(1+v-2v^2+9v^3-3v^4)/8\ge3v^3(1-v)/4 .
$$
结合 $f(C-f)\le C^2/4$ 与 (C5) 矛盾。于是 $f(C-f)\le 2d(C-2d)$ 给出
$$
 (5-3v^2)d^2\le(1+2v+3v^2)(1-v)^2d+2E .
$$
据此 $D$ 可与 $(1+2V+3V^2)(1-l)^2/(5-3V^2)+\sqrt E$ 取小。

### $3/2$ 次幂只需一边

对任意非负可和列 $a$，$\sigma=p_1(a),y=e_2(a)$，有
$$
 p_{3/2}(a)\le P(\sigma,y)
       =(\sigma-\sqrt y)\sqrt{\sigma+2\sqrt y}.                       \tag{C6}
$$
事实上，
$$
 p_{3/2}(a)=\frac{3}{2\pi}\int_0^\infty
    [t\sigma-\log\prod_i(1+t a_i)]\,t^{-5/2}dt .
$$
将乘积下界取为 $1+t\sigma+t^2y$ 即得 (C6)。右侧积分对 $y$ 的导数由 $t=x^2$、缩放和倒数换元得到 $-3/(2\sqrt{\sigma+2\sqrt y})$，$y=0$ 时积分为 $\sigma^{3/2}$。有限列用分部积分验第一等式，无限列用非负项单调极限。此证法允许 $\sigma^2<4y$。对只有两项的列取等。

由 (C5) 第一式上控 $p_{3/2}(A(3))$。先在 $\sigma=1+v^3$ 处，$y$ 从 $v^3$ 增到 $v^3+\tfrac32(1+v^2)w$，用 $P_{yy}=3/[4\sqrt y(\sigma+2\sqrt y)^{3/2}]$ 随 $y$ 非增的 Taylor 上端。另外支付 $6 B_1^3+\tfrac94(V^2+D+B_1^2)^2 B_1^2$，用 $1\le\sigma\le2.01$、$0\le y\le3$ 上 $P_\sigma\le6$、$|P_y|\le3/2$。这一段只在 $1-V^2>D$ 时使用。对 $p_{3/2}(A(2))$ 用首两项的下端，将第二项变为 $v^2+d$ 的代价不超过 $\tfrac32\sqrt{v^2+d}\,B_2$。对这两个数 $(1-d,v^2+d)$ 在 $y=v^2$ 取 (C6) 右端的凸切线，得
$$
 p_{3/2}(A(2))\ge 1+v^3-\frac{3w}{2(1+v)}-\tfrac32\sqrt{v^2+d}\,B_2 .
$$
把这些代入 $3e_3(A(3/2))=p_3-\tfrac32p_1p_2+\tfrac12p_1^3\ge0$，各幂和按 (C3) 交换，$p_1$ 的立方变化由 $3(2.01)^2 B_1^{3/2}$ 控制。整理得
$$
 w\left[\frac{v(1-\sqrt v)^2}{(1+v)(1+v^{3/2})}
     -\frac{3(1+v^2)^2 w}{8 v^{3/2}(1+v^{3/2})^3}\right]
 \le4B_1^{3/2}+(V^2+D+B_1^2)^2 B_1^2
             +(1+V^{3/2})\sqrt{V^2+D}\,B_2+3B_1^3 .                  \tag{C7}
$$
程序在方括号内用 $w\le(1-l^2)D$，仅当下端严格为正时才除。外面用 $w\ge(1-V^2-D)d$。每一步都只是缩小外包围。

## 5　三次换轴能够排除一个矩形的全部可能谱

其余区间使用 $1<i,j<3$ 的有限组实周期，全部为十六分数。对每个闭矩形
$$
 v\in[l,u],\qquad d\in[h,t]\subset(0,1),\qquad
        \alpha_i d\le d_i\le\beta_i d
$$
先以 $\alpha_i=\min(1,(i-1/i)/2),\ \beta_i=\max(1,i-1)$ 为界，在 $i=2$ 处用精确的 1。因为 $x g(x)$ 非增，$A_1(i)\le(1-d)^{(i-1/i)/2}$。因 $g$ 非增且凸，$d_i$ 非减，$i\ge2$ 时有 $A_1(i)\ge(1-d)^{i-1}$。上述两界确实包括真值。

记 $z_i=v^i,\ Y_i=z_i+d_i,\ \phi_{ij}=\phi_j(z_i,d_i)$，其中
$$
  \phi_j(z,D)=\frac{1-(1-D)^j-(z+D)^j+z^j}{jD}
       =\int_0^1 [(1-sD)^{j-1}-(z+sD)^{j-1}]\,ds .                    \tag{C8}
$$
因其随 $z,D$ 非增，记其在矩形端点的下上界为 $L_{ij},U_{ij}$。下界在下文的非负比值检验中可取正部，若取了正部而原下界不正，则该方向不用来收紧。程序要求 $U_{ij}>0$。

设
$$
 \omega_{ij}=\frac{(Y_i+\delta_i-s_i)^j-Y_i^j+\sum_{k>2} A_k(i)^j}{j},
 \qquad R_i=d_i/(i d).
$$
(C3) 的准确含义是
$$
          R_i(\phi_{ij}-\omega_{ij}/d_i)
           =R_j(\phi_{ji}-\omega_{ji}/d_j).                           \tag{C9}
$$
用 $Y_i^+=u^i+\beta_i t,\ P_i=B_1^i$，则
$$
 -N_{ij}=-(Y_i^+)^{j-1}B_i\le\omega_{ij}\le
           (Y_i^++P_i)^{j-1}P_i=H_{ij}.
$$
下端用凸性，上端把全部余根合并。令 $E_{ij}=(H_{ij}+(i/j)N_{ji})/h$，得
$$
 L_{ij}\,(d_i/d)\le(i/j)U_{ji}\,(d_j/d)+E_{ij}.                        \tag{C10}
$$
原下界不正时取零，(C10) 依然成立，因为右端非负。由此把 $\alpha_j$ 与 $(j/i)(L_{ij}\alpha_i-E_{ij})/U_{ji}$ 取大，把 $\beta_i$ 与 $[(i/j)U_{ji}\beta_j+E_{ij}]/L_{ij}$ 取小，后者只在分母正时使用。若有空区间则已排除。还可直接按 (C10) 取
$$
 \frac{R_j}{R_i}\ge\frac{(L_{ij}-E_{ij}/\alpha_i)_+}{U_{ji}} .
$$
三项沿 $i\to j\to k\to i$ 的下端乘积严格大于 1 即矛盾。

### 同一行的两条边必须共用同一尾质量

把 (C9) 括号中的数记为 $K_{ij}$。由它可知
$K_{ij}K_{jk}K_{ki}=K_{ik}K_{ji}K_{kj}$。若逐顶点 $K_{ij}\ge r_{ijk}K_{ik}$，且三个分子严格为正，则三个分母因 (C9) 也严格为正，故 $r_{ijk}r_{jki}r_{kij}>1$ 即矛盾。下文给一套只用区间端点的 $r_{ijk}$。

取 $D_i^-=\alpha_i h,\ D_i^+=\beta_i t,\ z_i^-=l^i,\ z_i^+=u^i$。所有实际相邻项含有同一个 $s_i\in[0,B_i]$，因而
$$
 \begin{split}
 K_{ij}&\ge \phi_{ij}-H_{ij}/D_i^- + m_{ij}s_i/d_i,\\
 K_{ik}&\le \phi_{ik}+ M_{ik}s_i/d_i,\\
 m_{ij}&=\left[(z_i^-+D_i^--B_i)_+^{j-1}-B_i^{j-1}/j\right]_+,
 \qquad M_{ik}=(Y_i^++P_i)^{k-1}.
 \end{split}                                                          \tag{C11}
$$
将余根总和 $Y_i+\delta_i$ 中的 $s_i$ 拆作尾部。拆开后 $j$ 次幂和的下降总是非负，按均值定理扣掉 $\sum_{a>2}A_a(i)^j\le s_i B_i^{j-1}$ 还给出至少 $j m_{ij}s_i$ 的下降。对 $k$ 次幂至多下降 $k M_{ik}s_i$。这就说明 (C11)。

令 $b_{ijk}$ 为 $\phi_{ij}/\phi_{ik}$ 的下端，先只用 $L_{ij}/U_{ik}$。当 $L_{ik}>0$ 且分子为正时可取
$$
 b_*=\max\left\{\frac{L_{ij}-H_{ij}/D_i^-}{U_{ik}},
               b_{ijk}-\frac{H_{ij}}{D_i^- L_{ik}}\right\}.
$$
若 $b_*>0$ 则
$$
 r_{ijk}=\min\left(b_*,
   \frac{b_* L_{ik}D_i^-+m_{ij}B_i}{L_{ik}D_i^-+M_{ik}B_i}\right).        \tag{C12}
$$
这是由 $K_{ij}\ge b_*\phi_{ik}+m_{ij}s_i/d_i$，对同一个 $s_i/(d_i\phi_{ik})$ 取分式的两端。若 $L_{ik}\le0$，只保留 $b_*$ 第一项并将 (C12) 中的 $L_{ik}$ 换为 $U_{ik}$。这时用固定的 $U_{ik}$ 分别上、下包住两条分式所用的公因子。未通过正号的顶点略去。

### 比值的单调性

若 $2D_i^++z_i^+\le1$ 且 $\min(j,k)\le2$，可以再用角点处的真实 $\phi_j/\phi_k$ 提高 $b_{ijk}$。$j<k$ 在 $(z_i^+,D_i^+)$ 取下端，$j>k$ 在 $(z_i^-,D_i^-)$ 取下端。证明如下。

在 $2D\le1-z$，若 $X$ 是 $[z,1-D]$ 上均匀量加上独立的 $[0,D]$ 均匀量，则
$$
  \phi_j(z,D)=(j-1)(1-z-D)\,\mathbb E X^{j-2}.                       \tag{C13}
$$
固定 $D$ 增大 $z$ 时，$X$ 按似然比次序增大。确实，原均匀密度按该次序，加入独立均匀量的核 $\mathbf1_{0\le y-x\le D}$ 具有非负二阶子式，按两点交换后积分即传递次序。将密度同乘 $X^{k-2}$ 后仍保持次序。对 $j<k$ 取递减的 $X^{j-k}$ 即得随 $z$ 非增。

固定 $z$，写 $A=1-z$。把 $X=z+t$ 和 $1-t$ 折合到 $0\le t\le A/2$，密度正比 $\min(t,D)/[D(A-D)]$，故 $D$ 增大时按似然比次序向中心走。若 $1<j<k\le2$，置 $p=2-j,\ q'=2-k$，$y=\tfrac12\log((1-t)/(z+t))$。折合后两权之比正比
$$
   \cosh^{p-q'}(y)\frac{\cosh(py)}{\cosh(q'y)} .
$$
它随 $y$ 非减，故随 $t$ 非增，按折合的分母加权即得结论。若 $1<j\le2<k<3$，原分子关于 $X$ 凸，分母凹，折合后分子随 $t$ 非增且分母非减，亦成立。$j>k$ 取倒数。没有对 $j,k$ 都大于 2 时声称比值有此性质。

## 6　核验及反向用途

运行 **python3 -B cycle_table.py --verify**，或先用 **python3 -B cycle_table.py --verify --row 19** 检验一段。先验固定 $x$ 的 56 个相邻闭区间，3 段直接结束，33 段由 (C5)–(C7) 结束，1 段由 (H4) 结束。余下 19 段按 $v,d$ 细分共 11,501 个闭矩形，其中 110 个上下端冲突，11,391 个三角乘积冲突，后者中 10,750 个用 (C11)–(C13)。每次分裂将公共端点给两侧，留存分裂方向与终止证据的顺序散列。任一未判定叶、深度超限或预算用尽都使程序失败。算法在整数格 $2^{-184}$ 上向外运算，十六分数次幂由四次有向开方及整数乘法构成。对数与指数用 [fine_verify.py](fine_verify.py) 的独立有理上下端。

若存在无隙支撑相，则任何满足这些共同前提的固定形状表都必须在 $s=T/9$ 满足 $2Z(2s)<Z(s)^2$。一份未控制端点误差的 Monte Carlo 平均值不能反驳该必要条件。C1 只对原物理提取的量成立。给定一张初始整盒经验表，先检查扇区、标签、归一、两次物理极限，以及被读出之外的内部路径，不能把单次经验表的谱当作真热迹。

**第二条核对路径。** 直接运行 **python3 -B recheck.py**。该程序不导入搜索程序或它的数值工具。它只从 [cycle-results.json](cycle-results.json) 取闭区间、最终出口和参数提示，另从 [cut-values.json](cut-values.json) 取有理割点，用有向 42 位指数、独立实现的对数级数和整数取界核对初段。之后按 [cycle-proof.txt](cycle-proof.txt) 每行的先序树重做分支。字母 v 表示横轴整数中点，d 表示纵轴几何中点的整数下端，两个子箱都包含切线。叶首字母 x 表示边界冲突，t 表示 (C10) 的三角，j 表示共尾的三角。紧跟的一个数字为更新次数提示，三角再取三个位置数字。位置在程序独立固定的十六分数列表中取。第二套计算在 $2^{-192}$ 的独立网格先包住一个十六次方根，再乘幂，覆盖 56 段和 11,501 叶。它检查每个叶上的充分矛盾，允许提前由更强的上下端冲突结束。两个程序共同依赖本页解析不等式和上游命题，均不验证指定物理轨迹的纯度。
