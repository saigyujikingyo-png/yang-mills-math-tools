# 换号的全部去向和逐对挑选的原场读数

2026-12-17，XD30–44。沿 [XD1–13](CUTS.md)、[XD14–29](REPORTS.md)。辅助时长 \(v\) 可任取。先给共同报告的估计，再处理每对号可以挑不同报告的情形。保留短时输入 XD7、10、11。下文没有使用 [PC61](../physical-count175/WALK.md) 的图，也没有对 \(c_d\) 附加趋零条件。

## 1　用一份向量估计支付动态费用

若报告 \(Y\) 只读正边起点在 \(E\) 的原边，令
\[
 b_v(E)=\inf_{0\le a\le1,\ a|_E=1}
 \left[L^{-4}\sum_x a(x)^2+
         {18v\over L^4}\sum_{x,\mu}|a(x+e_\mu)-a(x)|^2\right].
 \tag{XD30}
\]
可取多份试表的逐点最大，故 \(b_v\) 平移不变且次可加。令 \(\Pi_E\) 给出这些原边的条件期望，\(\Pi_G\) 对 XD9 的偶子群平均，\(m(\lambda)=\sqrt{1-e^{-v\lambda}}\) 仅作用于 \(H_0\) 的非负谱。则
\[
              \|\Pi_E m(H_0)\Pi_G\|^2\le 64 b_v(E).
 \tag{XD31}
\]
这是 [EX1、7](../physical-einstein168/SLICE.md) 的有限指数子群版。为核对，给单位标量 \(f\) 取 \(g=m(H_0)\Pi_G f,\ u={\cal D}H_0^{-1}g\)，常数项填零。于是 \(\|u\|^2\le v,\ {\cal D}_\rho^*u=g,\ H_1u={\cal D}g\)。对 \(a_e=a(x_e)\)，只读 \(E\) 的光滑试量分部给
\(\Pi_E g=\Pi_E{\cal D}^*_\rho(au)\)。
EX1 的 Hodge 等式舍去非负的外微分项后给出上端
\[
 \langle a^2u,H_1u\rangle
   -\sum_{e<e'}(a_e-a_{e'})^2 E_\rho\langle u_e,
                           (\nabla^2 S)_{ee'}u_{e'}\rangle .
\]
第一项在子群平移平均后应保留其符号。**不能**把每个余类上的 \(\langle u_e,(H_1u)_e\rangle\) 各自认成非负。为此令 \(L=2L'\)，把格分成各含 \(2^4\) 个顶点的胞，使用等均方表
\[
              a^\flat(2z+\eta)=\max_{\xi\in\{0,1\}^4}a(2z+\xi)
                      \quad(\eta\in\{0,1\}^4).
 \tag{XD32}
\]
每余类的均方相同，第一项正好是 \(\overline{(a^\flat)^2}\|g\|^2\le16\overline{a^2}\|g\|^2\)。第二项共面异边每行至多十八项，块范数至多一。共面起点最多跨两根不同轴上的一次胞界，按胞平均每次跳动的平方为 \(L'^{-4}\sum_z|\Delta_\mu\max_\xi a(2z+\xi)|^2\)。最大值的差平方不超过各项差平方之和，跨两格拆成两个相邻差，所以每轴这一项至多
\(64 L^{-4}\sum_x|\Delta_\mu a|^2\)。
共面差的平方再乘二并对所跨轴求和，无序对用 \(2ab\le a^2+b^2\) 给 \(9\|u\|^2\)。由 \(9\cdot128=64\cdot18\) 得 XD31。先作有限谱截断，再取闭包。偶子群费常数，全部普通平移时 EX7 给系数一。

给 \(Y\) 取 XD15 的 \(r\) 份时移，支撑并为 \(E_r\)。用 XD28 的 \(V=v_J\)，令 \(\widehat V=\Pi_{\mathcal Y} V\)。则
\[
 \begin{split}
 \|V-\Pi_G V\|^2&\le C/X,\qquad
       E\|V-\widehat V\|^2\le C\ell/r,\\
 \|m(H_0)V\|&\le\|V-\Pi_G V\|+\|V-\widehat V\|
                        + C\, b_v(E_r)^{1/2}.
 \end{split}\tag{XD33}
\]
所有范数均包含原场平均。第一项用 XD9 及 \(\|v_j\|=1\)。第二行在最后一项对 \(\widehat V\) 用 XD31 的伴随，因 \(m(H_0)\) 与 \(\Pi_G\) 对易。逐坐标平方求和只付 \(E\|\widehat V\|^2\le1\)，没有号数因子。按平稳半群，
\[
 \boxed{\quad
 \sum_{j,k} w^d_{jk}h^2(\mu^Y_{d,j},\mu^Y_{d,k})
    = 2\|m(H_0)V\|^2\le C[\ell/r+r b_v(E)] .
 \quad}\tag{XD34}
\]
这是同一批硬号、同一时长的真实表。没有先将起点和终点各抽一份独立原场。

## 2　只选 \(O(X\ell/\eta^2)\) 份报告就能覆盖全表

给任意一族 \(\mathcal F\) 的报告，先假定全部落在同一条 XD15 的窄带内，每份支撑 \(E\) 都有 \(b_v(E)\le B_v\)。记
\[
 d_{\mathcal F}(j,k)=\sup_{Y\in\mathcal F}
                  h(\mu^Y_{d,j},\mu^Y_{d,k}).
 \tag{XD35}
\]
对 \(0<\eta<1\)，存在至多 \(C X\ell/\eta^2\) 份报告合读成 \(Y_*\)，对所有满足 \(p_j^d,p_k^d\ge c_*/X\) 的号对同时有
\[
               d_{\mathcal F}(j,k)\le
                  h(\mu^{Y_*}_{d,j},\mu^{Y_*}_{d,k})+\eta .
 \tag{XD36}
\]
这里按静态律一次选取，选法不依赖动态表 \(w\)。

从空记录 \(R\) 起，每当 XD36 失效，就添加在该对上超过现有距离加 \(\eta\) 的一份 \(Y\)。记 \(\nu_i={\cal L}(R,Y\mid J=i)\)，
\(\nu_i^0={\cal L}(R\mid J=i){\cal L}(Y\mid R)\)，第二个因子为**不另给号**的原条件核。则
\[
 \begin{split}
 h(\nu_j^0,\nu_k^0)&=h(\mu^R_{d,j},\mu^R_{d,k}),\\
 I(J;Y\mid R)&=\sum_i p_i^d\,D_{\rm KL}(\nu_i\Vert\nu_i^0)
       \ge \sum_i p_i^d h^2(\nu_i,\nu_i^0)\ge c_*\eta^2/(2X).
 \end{split}\tag{XD37}
\]
第一行因给 \(R\) 后的核相同。第二行用 \(-2\log t\ge2(1-t)\) 和三角不等式。确实 \(h(\nu_j,\nu_k)\) 至少是所添 \(Y\) 的距离，故两端修正距离和超过 \(\eta\)。每添一份，\(H(J\mid R)\) 按 XD37 下降，起始至多 \(\log M_d\)。于是有限步内停止，包括报告字母连续时。这里没有对给定报告后的两臂互信息假设单调性。

将合读报告用于 XD34，坏号由 XD9 支付。若 \(\mathcal F\) 允许各份窄带中心不同，先将每一份分别移到统一中心附近，XD29 付 \(O(1/X)\) 的总平方距离误差，宽度多留两格。于是
\[
 \boxed{\qquad
 \sum_{j,k} w^d_{jk}d_{\mathcal F}(j,k)^2
 \le C\left[\ell/r+\eta^2+{rX\ell B_v\over\eta^2}\right].
 \qquad}\tag{XD38}
\]
这里上确界在求和内。可按每一对的真实距离单独挑位置、方向及函数，预算只按**一份**的上端 \(B_v\) 核算。若报告随对给出，比较的是同一份已挑报告在两种单端条件下的律。不能再把一份依赖原场未给边的选择规则当成只读所选边。

## 3　普通、斜向交区和更高余维

设 \(R=\lfloor L/64\rfloor,\ W=w+4,\ D_*=\log(R/W)\ge1\)。单份报告可使用
\[
 {\mathcal B}(d)=
 \{|t_d-u|\le w\}\ \cap
       \bigcup_{\alpha=1}^k\{|t_{e_\alpha}-u_\alpha|\le w\},
 \qquad e_\alpha\in{\mathscr N},\quad e_\alpha\ne d .
 \tag{XD39}
\]
坐标距离均取环距，读两端均在其内的全部原边。\(k\ge1\)，可重复，中心可任取。把每个交区在两个法向的最大环距记为 \(r'\)，分别用
\(\min(1,\log_+(R/\max(W,r'))/D_*)\)，再取最大。任意两不同法向具有绝对值为一或二的二阶子式。固定其余两个坐标，前两个坐标的同余方程至多两解，因所用非零子式有一项为单位。每层计数因此至多 \(2L^2\)，包括 \(e_i+e_j,e_i-e_j\) 的奇偶限制。任一相邻步至多使 \(r'\) 增减一。按 [EW27–28、90](../physical-correlation175/AUTONOMY.md) 的二维环带求和，半径 \(m\ge1\) 的外圈有 \(8m\) 个坐标值，差至多 \(1/(mD_*)\)，均方按半径二进分组。得
\[
               B_v=C k\left[D_*^{-2}+{v\over L^2D_*}\right].
 \tag{XD40}
\]
若只给普通轴，正交交区或同一时间片内的空间正负斜片都在这里。可取固定相容前缀中预给的任何有限 \(k\)。几何只看实际原格。

对更高余维，选 \(m=3,4\) 个线性独立的上述整行，包含 \(d\)。每个中心附近的各环距至多 \(w\)。取 \(k\) 份并，仍须共用一条 \(d\) 的窄带。记 \(\rho_*=(w+4)/L\)，截断取半径 \(W\) 内为一、\(2W\) 外为零、中间线性。每一小块计数 \(O(L^{4-m} W^m)\)，因为固定其余坐标后由任一非零整数子式的伴随矩阵给有界多解。得到
\[
           B_v=C k\left[\rho_*^m+(v/L^2)\rho_*^{m-2}\right].
 \tag{XD41}
\]
真实曲线、Wilson 圈及其整段加宽邻域只要能由上述原边覆盖，也可使用。

## 4　速率及首达时间

若 \(w+2\le c L\ell^{-4/3}\) 且 \(c\) 足够小，使 XD15 能用到最大 \(r\)，则 XD34、38 给
\[
 \begin{array}{ll}
 {\rm 共同一份}\ Y:&
 \displaystyle\sum w^d_{jk}h^2(\mu^Y_{d,j},\mu^Y_{d,k})
     \le C\left[\ell^{-1/3}+\sqrt{\ell B_v}\right],\\
 {\rm 每对各选}:&
 \displaystyle\sum w^d_{jk}d_{\mathcal F}(j,k)^2
     \le C\left[\ell^{-1/3}+(X\ell^2 B_v)^{1/3}\right].
 \end{array}\tag{XD42}
\]
第一行取 \(r\) 为 \(\sqrt{\ell/B_v}\) 与 \(c_0\ell^{4/3}\) 中较小者的邻近整数。第二行先取 \(\eta^2=\sqrt{rX\ell B_v}\)，再取 \(r\) 为 \((\ell/(XB_v))^{1/3}\) 与同一上限中较小者。选出的 \(r<\ell\) 或 \(\eta\ge1\) 时用 \(h^2\le2\)，零费用按连续极限。若较宽，直接按原宽度在 XD34、38 中选 \(r\)。

特别在 \(0\le v\le C_0 v_0\) 上，XD39 的逐对上端为
\[
 \boxed{\qquad
 \sum w^d_{jk}d_{\mathcal F}(j,k)^2
       \le C_{C_0}\left[\ell^{-1/3}+
                    (kX^2\ell^3/D_*)^{1/3}\right].
 \qquad}\tag{XD43}
\]
因而 [EW89](../physical-correlation175/AUTONOMY.md) 的 \(D_*\ge k X^2\ell^4\) 已给 \(O(\ell^{-1/3})\)。原宽度以 \(\max(1,w)\) 计，改用 \(W=w+4\) 最多改 \(\log 5\)，同阶。共同一份时仅需 \(D_*\gg kX\ell^2\) 使右端趋零。若 \(k\) 固定，XD41 的一条三余维管只需 \(\rho_*=o(1/(X\ell^2))\)，一只四余维盒只需 \(\rho_*=o(1/(\sqrt X\ell))\)，后两例是共同报告。

对普通原号 \(A\)，定义 \(m_A\) 为两端错率首达 \(1/4\) 的整数辅助时长。若有固定 \(\delta,\kappa>0\)，满足
\(\sum_{j:\min_{k\ne j} d_{\mathcal F}(j,k)<\delta}p_j\le1/4-\kappa\)，在 \(v=m_A\) 的左端至少为 \(\kappa\delta^2\)。故在 XD39 的 EW89 范围内
\[
 \boxed{\quad
 m_A\ge c_{\kappa,\delta}\,{L^2D_*\over kX\ell^2}
                 \gtrsim XL^2\ell^2 .
 \quad}\tag{XD44}
\]
若一份共同报告已有相同分离性，以 XD42 首行可改成 \(m_A\ge c_{\kappa,\delta} L^2D_* /(k\ell)\)。TV 分离也足够。故 [EW96](../physical-correlation175/AUTONOMY.md) 的厚度和分离前提下，快换号连同任意大条件熵的去向表一并排除。这一推论保留 XD7 的同史短时前提。没有证明原律一定具备这种分离性。
