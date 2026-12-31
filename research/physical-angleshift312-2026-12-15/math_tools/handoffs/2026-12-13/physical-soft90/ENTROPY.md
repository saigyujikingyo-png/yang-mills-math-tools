# 三向动量熵把放大代价从三次幂降到二分之三次幂

本页给比[一次横动量比较](README.md)更强的推导。
采用[同一实表、同一原相及普通真空](SOURCES.md)。
第一至三节是独立的放大不等式，最后一节接入
[本轮对数能窗 (32)](../physical-superlinear90/DISSIPATION.md)。
**尚未证明指定 Wilson 运行达到最后的短热迹上端。**

## 一、第一次增长时的熵上界

以初始空间 \(T=1\) 作单位，实盒沿空间立方 \(R^3\) 生长。
记 \(S(t;R^3)=\log\sum_i e^{-tE_i(R^3)}\)，
\(M(t;R^3)=\sum_i tE_i e^{-tE_i-S}\)。
\(S+M\) 是热概率列（每个重数分别列出）的 Shannon 熵。
考虑
\[
             t_R=A R^\gamma/m,\qquad 1\le R\le D .
\]
只要 \(t_R<R\)，就有
\[
 \frac{d}{d\log R} S(t_R;R^3)
       \ \le\ \frac{3}{1-t_R/R}S(t_R;R^3)-\gamma M(t_R;R^3).      \tag{14}
\]
固定时间沿空间每一轴用[普通迹比较 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md)，
时间方向直接按热谱求导即可。其实只需在首次到达上端时用**左差商**。
令 \(R'=R e^{-h}<R\)，保持 \(t_R\) 先走空间三轴，得
\[
 \begin{split}
 S(t_R;R^3)&\le\left(\frac{R-t_R}{R'-t_R}\right)^3S(t_R;R'^3),\\
 S(t_R;R'^3)&=S(t_{R'};R'^3)-\gamma h M(t_R;R^3)+o(h).
 \end{split}
\]
后一式的连续性用普通热根和稍短时间的一致尾界。
若 \(R>1\) 为从下方首次达到 \(S=\log B\) 之点，
则
\[
              S+M\le \left(1+\frac{3}{\gamma(1-t_R/R)}\right)\log B .
                                                                    \tag{15}
\]
上界不使用非零动量信息。

## 二、所有非零余类几乎等重

设初始数据满足
\[
 m\le K\le m\log m,\qquad
 \mathscr Z(1/m;1,1,1)\le K,\qquad
 G:=\inf_{\mathbf n_i\ne0} E_i(1,1,1)\ge c m\log m,\quad c>0.    \tag{16}
\]
下文取 \(A\) 为只依赖 \(c\) 的充分大常数。
令 \(1\le R\le\log m,\ 3/2\le\gamma\le2\)。
取 \(1/(32t_R)<q\le 1/t_R\) 的素数，
于是 \(u=q t_R\in[1/32,1]\)，\(\log q=\log m-O(\log\log m)\)。
素数的存在沿用[素数乘积 (9)](../physical-seed89/LINEAR.md)。

先把原立方改成长方体 \((u,R,R)\)。由[角度比较](../../2026-12-12/physical-thermal85/ROOTS.md)
及[联合标记](../physical-seed89/PLANES.md)，对充分大 \(m\) 一致有
\[
 \mathscr Z(128R^2/m;u,R,R)\le 2K,\qquad
       H(u,R,R):=\inf_{\mathbf n_i\ne0}E_i(u,R,R)\ge G/(128R^2).
                                                                    \tag{17}
\]
确切地先伸长两根轴，再将最后一根从 1 变成 \(u\)。
每步用左端 \(\tau=m^{-1/2}\)，三次角度倍率之积至多
\((1+o(1))R^2/u\le (32+o(1))R^2\)。
若上一步在时间 \(v\le128 R^2/m\) 有迹上端 \(K'\)，
扣面积后的真空指数 \(g(\tau)\) 至多 \(\log K'/(1-\tau)\)，
因为待变轴此时仍为 1，且 \(\tau>v\)。
所以按倍率同步增长时间，普通热迹至多多乘
\(\exp(O(R^2\log K/m))\)。能量回传的不等式只多出
\(O(R^2\log K)\)，由 (16) 吸收。这证明 (17)，也给出
\(g(u)\le g(\tau)\le 2\log(2K)\)。

现在仍在新**立方** \(R^3\) 和时间 \(t=t_R\)。
对 \(\mathbf a\in\mathbb F_q^3\) 定义
\[
 F(\mathbf a)=\sum_i e^{-t E_i(R^3)}
                 e^{2\pi i\mathbf a\cdot\mathbf n_i/q}.
\]
对于每个 \(\mathbf a\ne0\)，挑选一根非零的分量作 \(x\)。
[同一周期格换基](../physical-shear86/CUBE.md)
把它变成时间 \(R/q\)、空间 \((u,R,R)\) 的一张插入迹，
新时间缝的三个分子依次是 \(a_x^{-1},a_x^{-1}a_y,a_x^{-1}a_z\)，
分母仍为 \(q\)。换轴后可去掉这道缝，所付费用只来自
\(\mathbf n_i\ne0\)。所有移动方向都给出**同一个**去缝值
\[
 C=\exp\{(R/q)g(u)-t g(R)\}\ \mathscr Z(R/q;u,R,R)\le 3K .
\]
这里 \(g(x)=B(x,R,R)-x R^2P(\infty,\infty,R,R)\)。
\(R/q\le32R t\) 保证真空因子至多 \(1+o(1)\)。
又 \(R/q\ge R t\ge A R^2/m\)，故 (17) 足够用。
取 \(A\ge\max(256,2^{16}/c)\)，得
\[
 \begin{split}
 |F(\mathbf a)-C|
  &\le6K\exp\{-R H(u,R,R)/(2q)\}\\
  &\le 6K\exp\{-(A c/256) R^{\gamma-1}\log m\}
       \le m^{-100}\qquad(\mathbf a\ne0).
 \end{split}                                                       \tag{18}
\]
乘回共同裸压力的面积项完全相消。
(18) 比较的是各有号迹与同一个 \(C\) 的差，
所以可以先消掉这个常数再作 Fourier 反演。

若在第一节的首次接触点 \(F(\mathbf0)=B\)，
记 \(p_{\mathbf r}\) 为新立方上按普通热概率计的动量余类。
则
\[
 p_{\mathbf r}=\frac{1-C/B}{q^3}+
       \frac{C}{B}\mathbf1_{\mathbf r=0}+O(m^{-100}/B).          \tag{19}
\]
尤其 \(B=K(\log m)^2\) 时，每个非零余类至多有 \(2/q^3\) 的概率，
这些非零余类的总概率至少 \(1-O((\log m)^{-2})\)。
热概率按余类合并时熵不增，因而
\[
 S+M\ \ge\
 \big(1-O((\log m)^{-2})\big)\log(q^3/2)
           \ \ge\ 3\log m-O(\log\log m).                        \tag{20}
\]
这里用到了三个空间方向全体 \(q^3\) 个角，只查一维平移不能给 (20)。

## 三、立方的放大不等式

取
\[
       \gamma=\frac32+\frac1{\log\log m},\qquad B=K(\log m)^2.
\]
起点 \(R=1\) 时 \(S(t_1;1,1,1)\le\log K<\log B\)。
若有首次接触，取 \(m\) 足够大，\(\gamma\le2\)，
\(t_R/R=O((\log m)/m)\)，则 (15) 给
\[
 S+M \le
 \left(3-\frac1{2\log\log m}\right)
                  \left(\log m+3\log\log m\right),
\]
与 (20) 冲突。故 (16) 推出
\[
 \boxed{\quad
 \mathscr Z(e A R^{3/2}/m;\,R,R,R)\le K(\log m)^2
                 \qquad(1\le R\le\log m).
 \quad}                                                         \tag{21}
\]
这里 \(R^{1/\log\log m}\le e\)。时间中的 \(e\) 是常数，
在 \(3/2\) 次幂上不再损失固定幂次。

假设 (16) 中的普通迹和 \(G\) 上端、下端都给定，
(21) 只用同一张实表即可推出。若调用本轮
[对数窗 (32)](../physical-superlinear90/DISSIPATION.md)，
则 (16) 的动量下端直接成立。再在每只 \(R^3\) 上各用一次 (32)，
新长宽比 \(m_R=m/(e A\sqrt R)\) 满足
\(K(\log m)^2\le m_R^{1+10^{-10}}\)。
由此得到只依赖 \(c,A\) 和该窗常数的 \(b>0\)，使
\[
 H(R,R,R)\ge b\,m\log m/R^{3/2},
               \qquad 1\le R\le\log m .                          \tag{22}
\]
需要的 \(m\) 起点可统一，因为 \(m_R\ge m/(e A\sqrt{\log m})\)。

## 四、普通短迹允许 \(8/9\) 次对数

给定 (32) 的输入及前述依赖，存在绝对 \(\kappa>0\)，使充分大的有限 \(m\) 上有
\[
 \boxed{\quad
 \mathscr Z(s;T^3)\le K=\kappa m(\log m)^{8/9}
 \quad\Longrightarrow\quad
        \Delta_\xi\ge 16\lceil3K\rceil/(DT),
 \qquad D=2^{12}(K/m)^{1/4}.
 \quad}                                                         \tag{23}
\]
用普通热纯度的倒数作左边上端也可以。

在 \(T=1\) 单位，仍按[计数滤子 (9)–(13)](README.md)
用长、短两类边及 \(L_j=2^{11+6(3-j)}K D^{j-4}\)。
这里 \(D\) 与 (2) 的选择**不同**。验证 (10) 最后所需的 \(H\ge64L_j\) 如下。

* 有三根长边时，先从 (22) 在 \(R=D\) 得
  \(H(D,D,D)\ge b m\log m/D^{3/2}\)。
  对 \([D/2,32D]^3\) 逐轴用 (3) 同样的角度比较，
  固定倍率 \(32^3(1+o(1))\) 和 \(O(\log m)\) 的费用给出
  \(H\ge b_1 m\log m/D^{3/2}\)，其中 \(b_1>0\) 不依赖 \(\kappa\)。
  因 \(D^{1/2}=2^6 (K/m)^{1/8}\)，只要
  \(2^{23}\kappa^{9/8}\le b_1\) 就有 \(H\ge64L_3\)。
* 仅 \(j=1,2\) 根长边时，直接用 (16)、(3)，
  \(H\ge b_2 m\log m/D^j\)。
  这仍至少为 \(64L_j\)，因为 \(K=o(m\log m)\)，且 \(D^{2j-4}\le1\)。
* 全部形状的普通短时上端仍用 (3)。
  压回 \([1,2]^3\) 后 \(L_0/m=2^{-19}\)，
  故计数至多 \((1+o(1))K\exp(16\cdot2^{-19})<3K/2\)。
  (11) 的三次误差仍为相对 \(o(1)\) 加绝对 \(o(1)\)。

这样 (13) 及其后的固定秩回传逐字成立。
先固定这只有效的有限第二层盒和 \(h=\lceil3K\rceil\)，
以后才在对应的各第一层表做各自有限次递推。
物理相的低窗计数、真空和极限顺序均见[来源](SOURCES.md)。
