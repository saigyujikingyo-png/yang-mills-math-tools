# 用 \(16/15\) 次幂在同一张表内有限次放大

**条件定理。** 采用[第 89 轮 LINEAR](../physical-seed89/LINEAR.md) 的全部实表和原相传递前提。
在同一第二层表上取立方空间边长 \(T\)，普通真空归一的全 Gauss 热迹为 \(K(s,T)\)，
保留全部重数和中心扇区。设 \(m=T/s\) 充分大，则
\[
              K(s,T)\le m^{16/15}
                   \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0.        \tag{21}
\]
这里 \(\xi\) 只取同一原提取的指定支撑相。
用 \(m^{-16/15}\) 作普通热纯度下端也够，因为 \(K(2s,T)\le K(s,T)\)。
本页在每次重启用[整数动量窗 (70)](../physical-entropy91/BINARY.md)，只需该文
\(\rho=16/15\) 的情形。未给出所需 \(m\) 的实际起点，未证明指定 Wilson 运行达到该短时普通热迹上端。

## 1　设置和归纳

按[第 90 轮 RAISE](../physical-superlinear90/RAISE.md) 的几何和顺序，
以 \(T=1\) 为本次单位，\(L=\log m\)。
用 [BEND](BEND.md) 的 \(a,\gamma,p,b\)，取 \(C=1/a,\ \varepsilon=10^{-7}\)，
\(R_*=m^\varepsilon,\ \sigma=\varepsilon(1-3\gamma)>0,\ \theta=\sigma/10\)。
本次输入 \(K\le m^{1+\delta}\)，其中 \(0\le\delta\le1/15\)。
(70) 给非零联合动量能量下确界 \(G\ge c_*mL\)，\(c_*>0\) 对该段统一。

第 \(j\) 步允许 \(j\) 根边在 \([1,R_*]\) 且相互比值至多 \(C\)，其余空间边均为 1。
体积记作 \(V\)，\(H_j\) 只要求指定 \(j\) 根边中有非零动量坐标。
用 \(t_j=A_j V^{\beta_j}/m,\ B_j=m^{1+\delta+(j-1)\theta}\)，取常数

| \(j\) | \(\beta_j\) | \(A_j\) | \(b_j\) |
|---|---:|---:|---:|
| 1 | 1 | 2 | \(\min(c_*/4,1/2)\) |
| 2 | 0.99 | \(10^{80}C^{10}(1+1/c_*)\) | 0.9333 |
| 3 | \(\gamma\) | \(10^{80}C^{10}A_2\) | 1.93332 |

逐步得
\[
       \mathscr Z(t_j;\mathbf X)\le B_j,\qquad
       t_j H_j\ge b_j L .                                                \tag{22}
\]
第一步允许普通迹用 \(2B_1\)。
[POWER (26)–(28)](../physical-soft90/POWER.md) 用到 \(K\le m^2\) 的动量粗上端，
这里仍适用。其真空预算为在任意两根旁观边 \(Y,Z\in[1,R_*]\) 时，
对 \(v\ge1/32\) 有 \(0\le g(v)\le3L,\ 0\le-vg'_\pm(v)\le6L\)。
确实以左端 \(m^{-1/2}\) 逐轴比较，至多三次的时间倍率积为 \(O(R_*^3)\)，
从输入出发末时长 \(O(R_*^3/m)=o(m^{-1/2})\)，迹乘子为 \(1+o(1)\)。
(22) 第一步由实标记角度界和 \(G\) 直接得。
在 \(X_{\max}\le C^2\) 的形状，\(A_jV^{\beta_j}\ge2V\)，
后两步均有严格迹上端 \((1+o(1))B_1<B_j\)。

## 2　非零角与首次接触

设 \(j=2,3\)，上一步已证，写 \(t=t_j\)。取素数 \(1/(32t)<q\le1/t\)，
则 \(q>m^{0.999998}\)。任何 \(tE_i\le3L\) 的指定非零整数标记坐标可使其模 \(q\) 仍非零。
因为 (28) 给 \(\log(2+|n|)\le O(R_*^3 L)\)，小于候选素数乘积的对数。

对任一非零角 \(\mathbf l/q\)，沿一个非零分量对应的边 \(X\) 换轴。
由 RAISE (R3)，普通归一插入迹变为
\[
 F(\mathbf l)=e^{(X/q)g(u)-t g(X)}
  \sum_i e^{-(X/q)E_i(u,Y,Z)}
        e^{2\pi i l_X^{-1}(n_{i,u}+\sum_{k\ne X} l_k n_{i,k})/q},
             \quad u=qt\in[1/32,1].
\]
设 \(v=t_{j-1}\) 对应其余可变边，短边由 1 改为 \(u\)，
上一步给 \(\mathscr Z(64v;u,Y,Z)\le3B_{j-1}\)，
其余可变边中动量非零的下端为 \(b_{j-1}L/(128v)\)。
RAISE 第 2 节的 \(aXt/v\) 下端仍成立，因为所需的两个次数是
\(1.98,\ 3\gamma-0.98>0.0199\)。故即使时长只用 \(aX/q\)，
其余可变边上非零动量之和也为 \(O(m^{-100})\)。
余下相位只依赖 \(l_X\)，让两种非零分量同时出现即知所有非零角的值相差
\(O(m^{-100})\)，模至多 \(4B_{j-1}\)。

在普通迹 \(\le B_j\) 处反演，非零余类热权至多
\[
  2B_j/q^j+O(m^{-100})<m^{-b_j}
\]
因为 \(B_j\le m^p,\ j\cdot0.999998-p>b_j\)。
由整数重数和上述素数选择即得 (22) 的能量部分。
当普通迹等于 \(B_j\) 时，零余类所占比例
\(O(B_{j-1}/B_j+q^{-j})=o(1)\)，故 \(\langle t E_i\rangle_t\ge (b_j-o(1))L\)。

若普通迹达到 \(B_j\)，在此闭集上取体积最小形状。
最长边 \(X>C^2\)，令其变为 \(xX\)，\(a\le x\le1\)。
变后各边仍在允许范围，最小性给整段
\[
   \mathscr Z(t x^{\beta_j};xX,Y,Z)\le B_j,\qquad
                  t x^{\beta_j}H_j(xX,Y,Z)\ge b_jL .
\]
这里体积区间包括最长边并列的情形。
在固定时间 \(t\) 和固定的同一枚 \(q\) 上取
\[
  P(x)=e^{tg(xX)}\mathscr Z(t;xX,Y,Z),\qquad
  Q(x)=e^{tg(xX)}F_x(\mathbf e_X).
\]
普通换轴和上式分别给实谱
\(L\lambda_i=X[g(t)-E_i(t,Y,Z)]\)，
\(L\nu_i=(X/q)[g(u)-E_i(u,Y,Z)]\)，后一列系数为 \(e^{2\pi i n_{i,u}/q}\)。
两列都与 \(x\) 无关。按 [RAISE (R5)](../physical-superlinear90/RAISE.md) 的左差商，
\[
   P(1)=(1+o(1))B_j,\qquad
                 \frac{P'(1)}{LP(1)}\ge\beta_j b_j-o(1)>0.6.        \tag{23}
\]
确实时间从 \(t\) 缩至 \(t x^{\beta_j}\) 的对数迹增量除以 \(1-x\) 趋于
\(\beta_j\langle tE_i\rangle_t\)，而 \(tXg'_-(X)=o(1)\)。

## 3　调用复谱估计

\(P(1)\) 给单个 \(\lambda_i\le p\)，因 \(p-(1+\delta+2\theta)\) 有绝对余量。
\(\nu_i\le 3X/q=o(L^{-2})\)，且 \(\sum_i e^{aL\nu_i}\le4 B_{j-1}=o(B_j)\)。
\(x\ge1\) 用两列无符号和在 1 处的 \(x\) 次幂，给 [BEND (11)](BEND.md)。
沿 \(X\) 的同一缝差为
\[
        P(x)-Q(x)=
        \sum_i\big(1-e^{2\pi i n_{i,X}/q}\big)
                      e^{t(g(xX)-E_i(xX,Y,Z))}.
\]
第三步因此满足 [SPECTRUM (4)](SPECTRUM.md) 的全部条件，
且 \(X\tau=Xa^2>1\)，故 \(M\le3L+1,\ tM=o(1)\)。
由 BEND (12)，\(\lambda_i\ge1/2\) 的总热权为 \(o(B_j)\)。

第二步仍用 [POWER (41)–(44)](../physical-soft90/POWER.md) 的竖线。
取 \(h=25,\ h'=25-a,\ r=4.5\)。
在 \(0<x<1/10\)，\(b_2(x^{-0.99}-1)>8b_2>7.4\)，
余段 \(b_2(x^{-0.99}-1)+h'x\ge2\sqrt{0.97b_2 h'}-b_2>7.4\)。
并且 \(h'-p+1>7.4>r\pi/2+a h'+0.004\)，
\(r\sqrt{2z/h}>z+0.005\) 在 \([1/2,p]\) 的两端成立。
所以第二步也给同样的总热权上端。
按 \(j=2\) 后 \(j=3\) 的顺序，每步 (23) 左边因此至多 \(1/2+o(1)\)，矛盾。
这就完成 (22)。

## 4　只在末次传到原相

在第三步取全部边长 \(R_*\)，恢复原单位得
\[
 T'=R_*T,\qquad s'=A_3 R_*^{3\gamma}s,\qquad
 m'=m^{1+\sigma}/A_3,\qquad K(s',T')\le m^{1+\delta+2\theta}.
\]
充分大时 \(m'\ge m^{1+\sigma/2}\)，而
\((1+\sigma/2)(1+\delta-\theta)>1+\delta+2\theta\)。
所以下次可用 \(\delta'=\max(0,\delta-\theta)\)。
至多 \(\lceil1/(15\theta)\rceil\) 次降至零，再放大一次得
\(K_{\rm end}\le m_{\rm end}^{1-\theta}\le m_{\rm end}/2^{23}\)。
全部次数有限，常数对输入段统一，始终用同一张第二层表。
按 [LINEAR (1)](../physical-seed89/LINEAR.md) 的严格初值和
[原相低窗计数](../../2026-12-12/physical-cooling85/RANK.md)，
\[
                 \Delta_\xi\ge\frac{3}{2^{19}s_{\rm end}}
\]
对全部指定支撑相成立。这一传递依赖原第一层表和原立方扩盒的极限顺序，
没有将辅助长方体上的能量直接作为相内粒子质量。
