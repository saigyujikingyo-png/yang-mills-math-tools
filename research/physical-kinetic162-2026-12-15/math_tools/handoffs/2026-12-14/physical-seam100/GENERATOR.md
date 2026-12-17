# 对同一原片律的共享信息与容错秩

用 [SANDWICH](SANDWICH.md) 的同一提取及量词，保留
\(b\to\infty,\delta\to0\)。目标是原片 \(X,Y\) 的联合律 \(P=P_b\)，
允许 \(Q_{JXY}\) 的两片边缘在总变差 \(\epsilon<1\) 内。
\(J\) 是共同变量，给 \(J\) 后的两侧分别可有任意内部关联。
记 \(H_Q=I_Q(J:X,Y)\)，\(D_Q=I_Q(X:Y|J)\)。
定义 \(\mathcal A_s,\mathcal B_s\) 为 [MODES (16)](MODES.md) 中
\(a_s,b_s\) 的两项积分系数，\(0<s<1\)，
\(\mathcal F_s=\mathcal A_s+\mathcal B_s/s\)。则
\[
 \begin{split}
 H_Q+D_Q/s&\ge (1-\epsilon)\mathcal F_s{\cal N}-o_s({\cal N}),\\
 \log r+D_Q/[(1-\epsilon)s]&\ge\mathcal F_s{\cal N}-o_s({\cal N})
                  \quad\text{若 }|\operatorname{supp}J|\le r .       \tag{30}
 \end{split}
\]
连续共同变量第一行两个首项可同时达
\((1-\epsilon)\mathcal A_s,(1-\epsilon)\mathcal B_s\)，
有限支撑第二行在 \(0<\epsilon<1\) 时可达
\(\mathcal A_s,(1-\epsilon)\mathcal B_s\)，第二项指 \(D_Q/\mathcal N\)。
在严格要求 \(D_Q=0\) 的端点，若 \(C_\epsilon\) 为第一种共同信息下确界，
\(r_\epsilon\) 为所需非负乘积混合最小项数，
\[
 \boxed{\quad C_0\sim C_\epsilon/(1-\epsilon)
                  \sim\log r_\epsilon\sim c_D{\cal N},\qquad
                          c_D=15a_D={D\pi^2\over48}\quad}             \tag{31}
\]
其中 \(0<\epsilon<1\) 固定。这里 \(\mathcal N\) 计同一盒的物理体积比，
无需独立重复整张目标表。

## 1　下界允许删去固定比例的原测度

先取任意 \(P'\) 包含 \(J\) 且 \(P'_{XY}\le C_* P\)。
两片给定后按原圆补上 [SANDWICH §2](SANDWICH.md) 的外带、独立种子
及完整中间层。先只看外带及其各自的独立种子 \(D_1,D_2\)。
\(J\to(X,Y)\to(D_1,D_2)\)，有
\[
 I'(J:D_1,D_2)=I'(J:X,Y),\qquad
 I'(D_1:D_2|J)\le I'(X:Y|J)+C_* o({\cal N})
\]
由 (27) 的平均条件密度比。各侧独立抽核生成两张中间片。
若再加厚壁标签，不可默认 \(J\) 给两中片后与标签独立。
正确做法是只保留 \(J\) 和两张中间片的核心 \(A_0,B_0\)，
**重新按原条件律** \(P_{Z|A_0 B_0}\) 补壁和成败标签。
于是 \(J\to(A_0,B_0)\to Z\)，补完的真实坐标和标签联合律仍受
\(C_* P_{A_0 B_0 Z}\) 支配。给定 \(Z\) 后逐侧变换至 \(U,V'\)，
\[
 \begin{split}
 I'(J:U,V'|Z)&\le I'(J:X,Y),\\
 I'(U:V'|Z,J)&\le I'(X:Y|J)+o({\cal N}) .
 \end{split}
\]
第二行按 \(I'(A_0,B_0:Z|J)\le I'(A_0,B_0:Z)=o({\cal N})\) 计费。
在 [WALL (15)](WALL.md) 要用的只是成功两栏联合律对参考的
平均 KL，经投影及固定倍数支配仍为 \(o(\mathcal N)\)。
由 [第 98 轮 (24)](../../2026-12-13/physical-source98/TRADE.md)
第二行对 \(Z\) 平均，得到 (30) 的首行取 \(\epsilon=0\)。
常数可依赖 \(C_*\)，与 \(J\) 无关。
对任意误差 \(\epsilon\)，取公共部分 \((P\wedge Q_{XY})/\eta\)，
\(\eta\ge1-\epsilon\)，接 \(Q_{J|XY}\)。
在 \(Q\) 下接受到这份律，接受位使信息的加权均值至多多一位熵。
按[同卷 (32)](../../2026-12-13/physical-source98/TRADE.md) 即得 (30)。

## 2　生成上端的交叉项

在原长圆两外带 \(D_1,D_2\) 上保留读锥和私人种子，
记两核心的实际读数为 \(F=(A_0,B_0)\)。
令 \(J=(Z,J_1)\)，从 \(F\) 按上述原条件核补标签，
再给定 \(F,Z\) 在成功胞的标准坐标上调用同卷 (26) 的高斯后验。
有
\[
    I(J:F)\le\mathcal A_s\mathcal N+o(\mathcal N),\quad
    I(A_0:B_0|J)\le\mathcal B_s\mathcal N+o(\mathcal N).
\]
后者把失败胞和树坐标的增加量按 (15) 计入，
\(J_1\) 只读标准坐标与 \(Z\)。这里不要求后验给定后精确独立。
因为 \(J\) 只经 \(F\) 生成，(26)–(27) 给
\[
 \begin{split}
 I(J:X,Y)&\le I(J:F),\\
 I(X:Y|J)&\le I(D_1:D_2|J)
 \le I(A_0:B_0|J)+I(D_1:D_2)-I(A_0:B_0).
 \end{split}
\]
末两项之差为 \(o(\mathcal N)\)。将 \(D_1,D_2\) 对 \(A_0,B_0\)
逐个展开，两个单侧条件信息因给 \(J\) 不增，
双侧余项在已给两读数后不变。这避免了把条件依赖遗漏。

取有限字典时，联合信息密度超过
\(\mathcal A_s\mathcal N+\eta\mathcal N\) 的概率趋零，\(\eta>0\) 固定。
标签的信息期望 \(o(\mathcal N)\)，负部均值至多 \(1/e\)，
高斯后验相对于参考标号边缘的信息密度按
[第 98 轮 (31) 前的计算](../../2026-12-13/physical-source98/TRADE.md)
有 \(e^{-c_{s,\eta}\mathcal N}\) 上尾，真实律相对熵 \(o(\mathcal N)\)
按事件二分足够。换回真实标号边缘及投影回原两片每次只多一个
条件似然比负部。依同一文 (31)–(32) 抽字典、留余量再混入独立积，
得 (30) 的可达性。

## 3　严格乘积的端点

给定短弧和补弧各一张中片 \(J\)，两侧**精确**条件独立。
由 [第 98 轮 LAW (5)](../../2026-12-13/physical-source98/LAW.md)
及 (25) 分别用于 \(b,\lfloor b/2\rfloor,\lceil b/2\rceil\)，
\[
      I(J:X,Y)=(8+8-1)a_D\mathcal N+o(\mathcal N).
\]
补弧费用按长度至少 \(L/4\) 的普通迹上控为 \(O(R^3)\)。
若这里的标号信息密度 \(\iota\) 以不消失概率低于
\((c_D-\eta)\mathcal N\)，按此事件条件化，得到固定支配常数的律。
它在给 \(J\) 后的剩余互信息至多事件负对数，
而 \(I(J:X,Y)\le E'\iota+\log C_*\)。
按第 1 节固定 \(s\) 取下极限再令 \(s\downarrow0\) 矛盾。
所以低尾趋零，结合均值及负部，\(\iota/\mathcal N\to c_D\) 于一范。
截断二阶矩抽取字典，正如同卷
[LIMIT (35) 后](../../2026-12-13/physical-source98/LIMIT.md)，得 (31)。
格步较短的分支各式均直接来自该文。
精确条件独立的字典可能很大，这里没有给计算时间保证。
