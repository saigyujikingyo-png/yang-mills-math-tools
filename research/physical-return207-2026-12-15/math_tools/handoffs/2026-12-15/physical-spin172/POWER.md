# 分开计算硬切口、连续过渡和整盒行列式

2026-12-17，ES61–70。沿 [四次矩版本 ES49–60](FOUR.md)，使用 [ES17–44](SPIN.md) 同一条连续路径、同一反向积分。对任意预定 \(A>0\) 取
\[
 \begin{gathered}
 p=4/3,\quad r=\lceil\beta^{1/7}\rceil,\quad d=\lceil\beta^{1/14}\rceil,
 \quad H=\lceil\beta^2\rceil,\quad K=(1+\log\beta)^{C_A},\\
 B=1+\log\beta,\qquad D_0=K B\,\beta^{-1/14} L^3 .                \tag{ES61}
 \end{gathered}
\]
这里 \(C_A\) 足够大，满足 ES56。\(D_0=o(L^3)\)。

## 1　只给盒壁附近的零分支多收一份格宽

在 ES14 中换点权。设 \(b_x=\sum_{\operatorname{dist}(C,x)\le4}{\bf1}_{l_C=0}\)，\(m_x\) 表示商格点到小盒网壁的最大格距不超过四的指示。对 \(v_e\) 仍取 ES10 的弦长，\(l(e)\) 是归属盒分支。置
\[
 \begin{split}
 w_x={}&1+\sum_{\substack{\operatorname{dist}(x(e),x)\le4\\l(e)=1}}
      \left[\beta v_e^2+\frac{d^2}{\sqrt\beta}(1+\beta v_e^2)^{3/2}\right]
          +\beta d\, b_x(1+d\,m_x),\\
 \bar w_C={}&|C|^{-1}\sum_{x\in C}w_x .
 \end{split}                                                       \tag{ES62}
\]
在 ES56 的事件上
\[
                        \sum_C |C|\bar w_C^{4/3}\le C K V.       \tag{ES63}
\]
对第一分支，点权的 \(4/3\) 次和本身就有此界。每条边收费次数有界，
\[
 (\beta v_e^2)^{4/3}
    +\left[\frac{d^2}{\sqrt\beta}(1+\beta v_e^2)^{3/2}\right]^{4/3}
 \le C(1+\beta^2 v_e^4)
\]
因 \(d^{8/3}\beta^{-2/3}=O(1)\)。然后用 ES59。对零分支，每只盒内 \(m_x\) 只在 \(O(r^3)\) 个点为一，\(d\le r\)，所以一个零分支盒给本盒及固定多个邻盒的**均值**至多 \(C\beta d\)。由 ES56、59，总贡献至多
\[
        C r^4(\beta d)^{4/3}\frac{K V}{\beta^2}\le C K V,
          \qquad \frac47+\frac43(1+\frac1{14})-2=0 .              \tag{ES64}
\]
若对 \(m_x\) 先取上确界或直接对零分支点权作 \(4/3\) 次和，会损失此端点。仍用 ES63 的固定倍光滑截断。

## 2　三种宽度用同一刀

沿 ES17 的候选，每刀同时挑三个含横向扩大的带，厚度分别为 \(C_1,\ C_1 d,\ C_1 r\)，\(C_1\) 取固定充分大数。候选刀只避开同轴壁的 \(20d\) 邻域，宽带不作避壁计数。中带实际用于计数时可取 ES18–19 原来的 \(6d+20\) 层。每个带宽 \(s=1,d,r\) 在候选上的平均费用至多 \(C K s V^{3/4}=C K s L^3\)，因为 \(3-4/p=0\)。三个同时过关的候选仍占固定比例，不同宽度的权取乘积再归一。祖先只切到 \(R<L/\beta\)，故至多 \(C(1+\log\beta)\) 代。取 \(\mathcal B_s\) 为相应厚度的所有祖先带和叶内坐标薄片的并，可使 \(\mathcal B_d\) 含 ES19 的 \(\mathcal B\)，\(\mathcal B_1\) 含字面前缀两侧相邻两层，且 \(\mathcal B_r\) 包住所有碰到 \(\mathcal B\) 的小盒。于是
\[
 \sum_{x\in\mathcal B_s} w_x\le C K B\,s L^3,\qquad
              |\mathcal B_s|\le C s L^3,\qquad s=1,d,r .          \tag{ES65}
\]
叶内最粗按 \(C\beta d^2 s(L/\beta)^3\)，可吸收。实际角变动带的壁点、粗网缝及变动小盒计数仍用 ES19。这里只有费用的求和多一个 \(B\)，几何计数仍按 \(R^3\) 求几何和。前缀数和光滑权导数的上端不变。

## 3　作用量与散度密度

保留 [ES23–25](SPIN.md) 全局的两种带符号线性项及其截断。ES24 在新 \(D_0\) 下仍有超过任意对数幂的小尾。从精确带宽知每一项均有 \(|b_j|\le C\beta/d\)，包括用了有界对数延拓的位置。以下各类合并时计数次数有固定界。

* 面或散度星全属第一分支，且不碰粗网缝时，ES25 的余项由 \(C d^{-2}w_{x_j}\) 控制。ES26 不再用 \(\epsilon\) 提取一次幂，保留原三阶界 \(C\beta\sum_{e\sim j}|z_e|^3\le C d^{-2}w_{x_j}\)，正是 ES62 的第一行。ES65 取 \(s=d\)，总计 \(C K B L^3/d\)。
* 任何缺席的零分支散度星及碰零分支的面，其 ES23 线性项按 \(\beta/d\) 收。只要有一根零分支归属边，\(b_{x_j}\ge1\)（此处 \(b_x\) 指 ES62 的盒数）。故此项也至多 \(C d^{-2}w_{x_j}\)。散度只在严格内点计算，第一分支内点的所有入射边都属于它自己。
* 一张面若四根都是零分支，实际硬交换只有在起点跨过字面前缀时才会改价，另加当前一点正在 RT59 的固定多个面。前者在 \(\mathcal B_1\)，每张至多改 \(C\beta\le C w_{x_j}/d\)。ES65 取 \(s=1\)，总计 \(C K B L^3/d\)。面跨过第一轴定向缝也不影响完整交换。
* 若一张面同时用两类分支，至少两根边有不同归属盒，于是 \(m_{x_j}=1,\ b_{x_j}\ge1\)。实际粗价 \(C\beta\le C d^{-2}w_{x_j}\)，只在 \(\mathcal B\) 收。粗网缝的其余项（含定向缝）仍按 ES19 粗收 \(C\beta(d/H+d/\beta^3)L^3\)。

于是沿 ES27，仍有
\[
 |P(Y)-P(X_0)|+
 \left|\frac\beta2\sum_{C:\,l_C=1}
               \big(\|\delta Z_C(Y^g)\|^2-\|\delta Z_C(X_0^g)\|^2\big)\right|
        \le C\left[D_0+K B L^3/d+\beta(d/H+d/\beta^3)L^3\right]
        \le C'D_0 .                                               \tag{ES66}
\]
ES22 的 Haar 费用改为 \(C K B d L^3/\beta\)，仍可吸收。判断硬交换处用的是实际前缀，判断线性项处用的是平滑角。把这两处都放在同一个厚度下粗付会多出 \(d\)。

## 4　整盒行列式和壁规

ES60 给出两端的小域。用 ES6 和 \(\mathcal B_r\) 上的 ES65，按变动盒的**全部非壁边**求和，有
\[
 \begin{aligned}
 \sum_{C\in\mathcal A:\,l_C=1}
 |\log\det M(Z_C(Y^g))-\log\det M(Z_C(X_0^g))|
   &\le C\sum_{C\in\mathcal A:\,l_C=1}\sum_{e\in D(C)} |Z_e(X_0^g)|\\
   &\le C(r L^3)^{1/2}(K B\,r L^3/\beta)^{1/2}
    \le C D_0 .                                                   \tag{ES67}
 \end{aligned}
\]
首行用每组四个向量的欧氏平方和保持，故输出一范至多固定倍输入一范。末式 \(r/\sqrt\beta=O(\beta^{-5/14})\)。没有把行列式差只定位于角在开区间的边。这样 ES31–33 仍成立。ES35 收取的对数费用为
\[
   C (d/r+d/\beta^3)(\log\beta)L^3\le C D_0 ,                     \tag{ES68}
\]
因 ES4 只是常数幂变为 \(12\)。ES36 的粗导数费用 \(C_j r^4\log\beta\) 在对数上仍可吸收。ES37–42 的全域导数和补能预算只读 \(d,\beta,L\)，不需更改。所有截断损失合计 \(O_A(B^{-A})\)。特别 \(K\) 的选取只依 ES49 的固定幂和 \(A\)，与候选前缀个数无关。

## 5　对原核的传出量

因此 [ES43–47](RETURN.md) 成为，对每个预定 \(A>0\)，存在固定 \(C_A',C_A''\)，
\[
 \boxed{\begin{gathered}
 D_A=L^3\beta^{-1/14}(1+\log\beta)^{C_A'},\\
 \sigma_{12}v=-v\quad\Longrightarrow\quad
 \langle v,T_n^m v\rangle
    \le C_A''\big[(1+\log\beta)^{-A}+e^{C_A''D_A}/m\big]\|v\|_\infty^2 .
 \end{gathered}}                                                  \tag{ES69}
\]
\(\|v\|_\infty\) 取整张有限实列的逐场欧氏上确界。\(n\ge2\) 为任意偶数，原同名指定色，\(T_2\) 就是式 (29)。两份扩散 \(e^{-m\mathcal H}\) 也有同一上端。若只需 \(o(1)\)，取 \(A=1\) 即可。在同史原真片号 \(h=e_A\)、普通 S1 无界支上，取充分大固定 \(C\)，
\[
  \sup_{n\ {\rm 偶},\ m\ge e^{C D_1}}
       \big(\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\big)=o(1),
      \qquad \log m_A\le C D_1+O(1)=o(L^3).                       \tag{ES70}
\]
\(A\) 在 \(D_A\) 的下标只表预设的尾界幂，和原标签随机变量不同。ES69 是带小例外概率的有界读数估计，ES70 是辅助时钟上端。未在 \(m=m_A\) 给出式 (29) 的损失下端，也未给任何物理时间谱隙。
