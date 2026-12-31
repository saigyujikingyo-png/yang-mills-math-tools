# 消去独立两路后，按角频率配路径的正转移

本页在 [Stair](Stair.md) 上增加两个步骤。第一，每一步都在同一份记录中以两条独立条件路的**实际矩阵逆**作归一，并将输入输出端点用已知路径接回。第二，对不同阶的颜色球谐，改用预先安排的不同横向间距。这样在一个随格增长的偶阶窗口内，逐段的真实比较算子保持非负密度，严格降低方差与相对熵。二阶恰好用 Stair 的原路径。只要初始密度在窗口内，以下正性和收缩就不需要选择高阶输入。

## 1　各阶用哪些原路

沿用 [Stair P1–2](Stair.md) 的普通原场、\(b,\beta,t,n\)、截面 \(D=[-4n,4n]^3\)、纵轴 \(x\)、横轴 \(y\)、公共管外记录 \(O\)。仅更改段数，取
\[
 J=\lfloor\sqrt{\log n}\rfloor,\qquad
 m=\lfloor\exp(\sqrt{\log n}/8)\rfloor,\qquad N_{\min}\ge16mb .
\]
所有路都从同一起点走到纵坐标 \(rb\) 处的同轴端点，\(0\le r\le m\)。\(H_i=G_D(0,i e_1)\)，\(S_r=t\sum_{i=1}^r H_i\)，\(S_0=0\)。用 \(V_\ell=\mathcal H_\ell(S^2)\) 表归一面积下实球谐，\(D_\ell(X)\) 表群元 \(X\) 的整数自旋 \(\ell\) 推前旋转。取偶数 \(2\le\ell\le J\)。

每个前缀第一条路 \(X_r\) 都取直纵轴，使用自旋一。另一条路 \(Y_{r,\ell}\) 用自旋 \(\ell-1\)。置
\[
   w_\ell=\frac{\ell}{2(\ell-1)}\in(1/2,1],\qquad
   k_i=\min\{j\ge i:H_j\le H_i/2\}.
\]
其中寻址只需到一个固定倍数 \(K i\)。确实 [Stair P12](Stair.md) 给 \(c/i\le H_i\le C/i\) 一致到 \(i\le\sqrt n\)，故取 \(K>2C/c\) 即可。每段的 \(b\) 个纵步按以下次序安排第二条路的横坐标，
\[
  i\text{ 用前 } b_{i,\ell}
    =\left\lfloor b\frac{w_\ell H_i-H_{k_i}}{H_i-H_{k_i}}+\tfrac12\right\rfloor
        \text{ 步},\qquad
  k_i\text{ 用剩下的步}.
\]
长度零的部分跳过。横坐标改变时沿第一横轴直连，最后从所在高度直回纵轴。相邻段交接直接从旧高度走到新高度。所有横接头均在 \(O\) 里，没有共同纵键，表只由 \(b,\beta\) 决定。\(w_2=1\)，故二阶完全等同原阶梯路。记第 \(a\) 步的横向距离为 \(h(a,\ell)\)。有
\[
  S_{r,\ell}=\beta^{-1}\sum_{a=1}^{rb} H_{h(a,\ell)}
              =w_\ell S_r+O\big(\log(2m)/\beta\big).                \tag{F1}
\]
舍入每段只损失 \(H_i/(2\beta)\)。

对每条前缀取
\[
 \begin{aligned}
 C_{r,\ell}&=E[D_1(X_r)\otimes D_{\ell-1}(Y_{r,\ell})\mid O],\\
 D_{r,\ell}&=E[D_1(X_r)\mid O]\otimes E[D_{\ell-1}(Y_{r,\ell})\mid O].
 \end{aligned}                                                       \tag{F2}
\]
\(D_{r,\ell}\) 的下标含逗号，表示对两条原路用独立重抽的完整管内场。取固定等距交织
\(L_\ell:V_\ell\to V_1\otimes V_{\ell-1}\)，将对称无迹张量的第一槽单独拿出即可。剩余各槽仍对称无迹，归一内积的固定系数由等距要求决定。令 \(Z_r\) 是从公共起点到第 \(r\) 个终点的任一 \(O\) 可读路径，例如先走到管外第一横轴的锚线，再走纵向，最后沿横轴返回。记 \(Z_{r,\ell}=D_\ell(Z_r)\)。定义作用在公共起点的实际比较矩阵
\[
 \boxed{\quad K_{r,\ell}= Z_{r,\ell} L_\ell^*
          D_{r,\ell}^{-1} C_{r,\ell} L_\ell Z_{r,\ell}^{-1},
               \qquad K_{0,\ell}=I. \quad}                           \tag{F3}
\]
所有逆只在下述同时可逆事件上取。规范变化只在公共起点产生共轭。\(D^{-1}\) 的操作在终点两槽上进行，投影放在求逆之后。

另有一份无需逐场求逆的确定性比较。用原场平均后，拟合独立两路最佳共同系数
\[
 \bar K_{r,\ell}=
 \frac{E\operatorname{Tr}(L_\ell^*D_{r,\ell}^* C_{r,\ell}L_\ell)}
      {E\|D_{r,\ell}L_\ell\|_{\rm HS}^2}\,I_{V_\ell}.
                                                                    \tag{F4}
\]
所乘实数恰好最小化
\(E\|(C_{r,\ell}-s D_{r,\ell})L_\ell\|_{\rm HS}^2\)。分子分母各自为端点点规不变量，均可用同一 \(O\) 下的独立管内副本计算。以下每一条结论均可整套改用 F4，此时不需好事件。F4 不等于对 F3 的逐场比直接求期望。

## 2　逐段真实比较的方差与相对熵

取无向轴 \(S^2/\{\pm1\}\) 的均匀概率 \(\nu\)，即只看偶函数。令
\(\mathcal E_J=V_0\oplus V_2\oplus\cdots\oplus V_{2\lfloor J/2\rfloor}\)。
在此空间令 \(K_r\) 由 F3 的各块给出，常数上一律为恒等。置
\(T_r=K_r K_{r-1}^{-1}\)，\(s_r=t H_r\)。在概率至少 \(1-O(n^{-1/4})\) 的同一事件上，所有 F3 和 \(T_r\) 同时存在，\(T_r\) 都是保均匀概率的正核在 \(\mathcal E_J\) 上的限制。对任意 \(f\in\mathcal E_J\) 和任意非负 \(p\in\mathcal E_J\)、\(\int p\,d\nu=1\)，可见场后再选，逐步有
\[
 \boxed{\quad
   \operatorname{Var}_\nu(K_r f)
           \le e^{-7s_r}\operatorname{Var}_\nu(K_{r-1}f),\qquad
   {\rm Ent}_\nu(K_r p)
           \le (1-c s_r)\,{\rm Ent}_\nu(K_{r-1}p).
 \quad}                                                             \tag{F5}
\]
这里的熵相对于均匀颜色律。除非此步输入已是常数，均为严格下降。全程有更强的末端上界
\[
 \begin{split}
 \sup_{\operatorname{Var}_\nu f>0,\ f\in\mathcal E_J}
      \frac{\operatorname{Var}_\nu(K_m f)}{\operatorname{Var}_\nu f}
   &=e^{-8S_m}(1+O(n^{-1/4}))
      =e^{-8t c_*}m^{-2t/\pi}(1+o(1)),\\
 {\rm Ent}_\nu(K_m p)&\le C e^{-8S_m}{\rm Ent}_\nu p .
 \end{split}                                                        \tag{F6}
\]
二阶任一非零球谐达到第一式的渐近。对 \(p=1+\delta f\) 在 \(\delta\to0\) 下取熵比，得到同一阶的下端。非负输入可以有零点，逐段上端不要求它接近均匀。

F5 由已归一的实际矩阵组成。\(C,D\) 两种条件平均各有真实联合概率解释，矩阵逆本身不被当成随机运送。证明在 \(\ell>J\) 的补全只用来验证窗口内的正性和熵不等式。没有为这些更高阶给出同一路的真实去因子比较。

## 3　比较矩阵的相对误差

实际需要的估计是同时对所有 \(r,\ell\)
\[
 \|e^{2\ell S_r}K_{r,\ell}-I\|_{\rm op}\le C n^{-1/4},
 \qquad
 \|e^{2\ell S_r}\bar K_{r,\ell}-I\|_{\rm op}\le C n^{-3/8}.          \tag{F7}
\]
先在 [Stair P7](Stair.md) 的共同树规中作单步展开。设 \(J_{d,\alpha}\) 是整数自旋 \(d\) 上的李导数，范数至多 \(2d\)，平方和为 \(-4d(d+1)I\)。记
\[
 B_\ell=\sum_{\alpha}J_{1,\alpha}\otimes J_{\ell-1,\alpha}.
\]
其在总自旋 \(\ell,\ell-1,\ell-2\) 上的值依次为
\(-4(\ell-1),4,4\ell\)，由两槽 Casimir 的差的一半给出。为见分解齐全，可将 \(\mathbb R^3\otimes V_{\ell-1}\) 分别作完全对称去迹、以叉积作无穷小旋转及缩并，映到上述三种不可约空间。三者非零，维数和为 \(3(2\ell-1)\)。特别 \(B_\ell L_\ell=-4(\ell-1)L_\ell\)。

记 \(g_i=G_D(i e_1,i e_1)\)，\(h=h(a,\ell)\)，第 \(a\) 步的独立主标量为
\(d_{a,\ell}=\exp[-(4g_0+2\ell(\ell-1)g_h)/\beta]\)。两中心在相应自旋下的旋转张积记为 \(U_{a,\ell}\)。对 F2 的单步条件矩阵，除该标量后，分别与
\(e^{H_h B_\ell/\beta}U_{a,\ell}\)、\(U_{a,\ell}\) 的两个算子误差之和 \(E_{a,\ell}\) 满足
\[
            \|E_{a,\ell}\|_q\le
         C J^3 n^{7/2} q^{3/2}\beta^{-3/2},\qquad 1\le q\le n .
                                                                    \tag{F8}
\]
确实在 P7 的截断对数二阶展开中，两个导数各至多 \(2J\)，协方差误差付 \(C J^2\)，三阶和截断例外付 \(C J^3\)。独立主标量的倒数至多二，二次指数替换的 \(C J^4\beta^{-2}\) 也在 F8 内。这里不是逐个矩阵元估计，故不付维数。取 \(q=n\) 及对 \(\ell\) 的并集，除概率 \(J e^{-n}\)，同时有
\[
             \sum_{a=1}^{mb}E_{a,\ell}\le C J^3 m/n .
\]
称此事件为 \(G\)。

对每个 \(\ell\)，置 \(W_{a:r,\ell}=U_{a,\ell}\cdots U_{rb,\ell}\)，
\(U^{(r,\ell)}=W_{1:r,\ell}\)。令
\[
 Z_*=\max_{\ell,r}\frac1\beta\sum_{a\le rb}H_{h(a,\ell)}
  \|W_{a:r,\ell}^{-1}B_\ell W_{a:r,\ell}-B_\ell\|_{\rm op}.
\]
同一高度的每个连续纵段至多 \(b\) 步，有至多 \(2m\) 段。由 [Rows R9–10](../physical-tube288/Rows.md) 用整段 \(b\) 的窗口支付任一末 \(h'\le b\) 步的相对中心弦距，其二范至多 \(C/\sqrt n\)。可将这 \(h'\) 步嵌入同坐标的长度 \(b\) 窗口，固定横截面树和条件核，起始锚框架的改变只给共同共轭。对固定 \(a,\ell\)，全体后缀的相对弦距用当前剩余段与随后各完整段之和控制。换成两槽中心相同付 \(CJ\) 倍弦距，乘 \(\|B_\ell\|\le4J\)。再对各阶求和，得
\[
                 \|Z_*\|_2\le C J^3 m(1+S_m)/\sqrt n .               \tag{F9}
\]
用外部锚键恢复原标架时，各首末框架只多乘共同旋转，右边框架与 \(B_\ell\) 对易。

写 \(d_{r,\ell}^\circ=\prod_{a\le rb} d_{a,\ell}\)。在 \(G\) 上逐步用 [Stair P10](Stair.md) 的有序乘积估计，得
\[
 \begin{split}
 \|D_{r,\ell}/d_{r,\ell}^\circ-U^{(r,\ell)}\|
        &\le C J^3m/n,\\
 \|C_{r,\ell}/d_{r,\ell}^\circ-
       U^{(r,\ell)} e^{S_{r,\ell}B_\ell}\|
        &\le C e^{4\ell S_{r,\ell}}(J^3m/n+Z_*) .
 \end{split}
\]
因此当输入限在 \(L_\ell V_\ell\) 时，第二行再除以
\(q_{r,\ell}=e^{-2\ell S_r}\) 并用 F1，主项成为 \(U^{(r,\ell)}L_\ell\)，额外误差由
\[
 F=C e^{8 J S_m}(J^3m/n+Z_*)+C J\log(2m)/\beta,\qquad
                     \|F\|_2\le C n^{-3/8}
\]
控制。最后一式用
\(e^{8 J S_m}\le n^{1/(4\pi)+o(1)}\)，\(J^3m(1+S_m)=n^{o(1)}\)。
故除 \(O(n^{-1/4})\) 的概率，同时有 \(G,\ F\le n^{-1/4}\)。独立主项除标量后在正交矩阵附近，逆的范数至多二。这就给出 F7 第一式，任一锚路径的旋转都不改误差。

在 \(G\) 上把 F4 的分子除以
\((2\ell+1)(d_{r,\ell}^\circ)^2 q_{r,\ell}\)，分母除以
\((2\ell+1)(d_{r,\ell}^\circ)^2\)，相对一的差都至多 \(C(F+F^2)\)。在 \(G^c\) 上用真实矩阵的收缩性，放大至多 \(e^{C J^2 m}\)，概率 \(J e^{-n}\) 足够。分别积分再除即得 F7 第二式。

## 4　正性与收缩

F7 的近标量式直接给
\[
         T_r|_{V_\ell}= e^{-2\ell s_r}
                              [I+O_{\rm op}(n^{-1/4})] .
\]
令 \(\rho=e^{-2s_r}\)。对单位二球，标准 Poisson 核的偶部为
\[
 P_\rho(u,v)=\frac{1-\rho^2}{2}
 \left[(1-2\rho\,u\cdot v+\rho^2)^{-3/2}
                 +(1+2\rho\,u\cdot v+\rho^2)^{-3/2}\right].
\]
它在偶 \(\ell\) 阶为 \(\rho^\ell\)。可直接对 Legendre 生成函数
\((1-2\rho x+\rho^2)^{-1/2}\) 作用 \(1+2\rho\partial_\rho\)，再取偶部及球谐加法公式。凸性给
\[
                     P_\rho(u,v)\ge
               (1-\rho^2)/(1+\rho^2)^{3/2}\ge c_0 s_r.
\]
最后一步用 \(0<s_r\le g\)。在 \(2\le\ell\le J\) 的每个偶阶把 Poisson 系数矩阵换成真实 \(T_r\) 的对应块，常数与高阶不动。球谐再生核给总核改变量至多
\(C\sum_{\ell\le J}(2\ell+1)n^{-1/4}\le C(J+1)^2n^{-1/4}=o(1/m)\)。
因 \(s_r\gtrsim1/m\)，改后核仍至少 \(c s_r\)，行列积分仍为一。于是每一步分出 \(c s_r\) 的均匀分量，余下保均匀，用凸性得 F5 的熵界。非恒定块的平方范至多 \(e^{-8s_r}(1+C n^{-1/4})\le e^{-7 s_r}\)。这证明 F5 及 F6 的方差结论。

末步对任意窗口内的密度用 F7 直接求和。去掉常数的末步核上确界至多
\(C\sum_{\ell=2,4,\ldots}(2\ell+1)e^{-2\ell S_m}\le C'e^{-4 S_m}\)
于充分大 \(m\)。因此
\(\|K_m p-1\|_\infty\le C'e^{-4S_m}\|p-1\|_1\)，用 Pinsker 和
\(\log x\le x-1\) 得 F6。期间输入始终在窗口内，各步算子的乘积**恰好**是 \(K_m\)。

## 5　二阶无需调整路径

若只关心 \(V_0\oplus V_2\)，保留 [Stair P1](Stair.md) 的原段数 \(m=\lfloor n^{1/8}\rfloor\)。只用 \(w_2=1\) 的路线。由 Stair P11 在原事件上得 F7 第一式，误差改为 \(O(n^{-3/16})\)，F4 用同页积分误差 \(O(n^{-1/4}\log(2n))\)。它们仍为 \(o(1/m)\)，第 4 节原样适用。故二阶的 F5–6 对所有非负 \(1+u^t Q u\)、\({\rm Tr}\,Q=0,\ Q=Q^t\) 成立，允许 \(I+Q\) 奇异。该结论用整体比较矩阵 F3。Stair P6 直接用两份实际输出之熵的比，二者归一方法不同。

