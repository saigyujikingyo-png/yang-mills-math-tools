# 原场与误差

普通各向同性 SU(2)，\(\beta=2.299188\)，时间周期 288，空间 \(4^3\) 或 \(6^3\)。固定 \(z\) 为法向，所有磁面均为正向绕行的半迹。\(R_x,R_y\) 分别为在同一切点的 \(xy\) 面上沿 \(x,y\) 加长至两格的矩形。主检验读
\[
 g_1(x)=\tfrac12(p_{xz}-p_{yz})(x+\hat z),\qquad
 g_2(x)=\tfrac12[R_x(x+\hat z)R_x(x+2\hat z)-R_y(x+\hat z)R_y(x+2\hat z)] .
\]
最远到旧片正侧第二层。旧控制是同一旧片的切向平均 \(b=\overline{(R_x-R_y)/2}\)。同时记录各切点的符号再作平均。符号本身不能代替给完整有向旧片。两支把该片根上全部三个正向空间链接固定。[方向标签的原推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a763a63fc6332116611451ce44c1b58cae43ec63/research/oriented-wilson-2026-12-04/math_tools/handoffs/2026-12-04/oriented-wilson/ORIENTATION.md)

时间准备取 \(M=L^{-3/2}\sum(p_{xz}-p_{yz})\)，\(f_d=\sum_{j=1}^3c_j P^{jd}M\)，\(c=(1,-44,256)/256\)。\(d=1\) 使用主控冻结的 \(f_\star\)，\(d=4\) 是同一裸耦合上另一物理步长。晚时推广要求另行匹配。给定中央真空片，正负半臂独立。取 \(F_d^\pm=\sum c_j M(X_{\pm jd})\)，则 \(\mathbb E F_d^-F_d^+=\|f_d\|^2\)，\(\mathbb E[(F_d^-+F_d^+)g/2]=\langle f_d,g\rangle\)。原场对时间起点全平均。单个面每次只积一根自由法向边，再对同一面两种选择取平均。相反两臂的任意一对位置至少相隔两格，两根被积空间链接无共面作用，双臂积的期望保持。单边的 \(I_2/I_1\) 连分式截到 48 阶，\(6\beta/2<7\) 给单比误差 \(7^{96}/(49!)^2<4\,10^{-45}\)。

主试验和独立的逐坐标确认各自用两盒、每盒 16 条独立外链、每链 12 帧。冷热交替起步，四格热化 320 次、六格 384 次，间隔 6 次全扫。每帧四个切口。两支各从原父场出发并保留各自随机数，先完成第 4、6、8 次核扫取平均，再乘两支。合计 64 条外链、768 帧、3072 对同根支。统计单位按整链。每次抽样结束后均以相同种子从头重跑，核对全部父场指纹与所有浮点列。主表开放后另行登记的确认组使用两套全新随机种子。[首组预注册](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e29ad6bc1108ca93788fab29d517e350802a56c6/research/local-plane-score-2026-12-04/math_tools/handoffs/2026-12-04/local-plane-score/design.json) · [独立确认预注册](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b21351aeb38df4363f17c38b602b5deb6107ccc5/research/local-plane-score-2026-12-04/math_tools/handoffs/2026-12-04/local-plane-score/site-design.json)

**热圆到同盒真空。** 两端外部不需要混合率。两支平均的乘积在先积掉支内随机数后，仅依赖于宽 28 的真实原弧。端点核 \(k_s\) 归一至真空转移，\(S_s=\operatorname{Tr}(P^s)-1\)。对以 \(B\) 控制绝对值的弧读数 \(Y\)，
\[
 |\mathbb E_\pi Y-\mathbb E_\circ Y|
 \le B\{\sqrt{(1+S_{56})S_{520}}+S_{288}\}.
\]
按弧的真空端点密度 \(k_{28}\) 对 \(k_{260}-1\) 取 Cauchy 即得。更短的读数可放在同一弧内。四格用 \(S_8<.420,\lambda_1<.898\)，六格用 \(S_6<.256,\lambda_1<.797\) 的既有普通短圆工作事件。各盒另计 .015。相同端点用于多行只计一次。[上游有限盒真空校正](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a1db50379a613800fad3854dadf0289d1230a283/research/endpoint-cross-2026-12-04/math_tools/handoffs/2026-12-04/endpoint-cross/VACUUM.md)

主表 152 个双侧整链 Student 工作区间，Bonferroni 总风险 .04。独立确认 18 个双侧区间总风险 .01。两项分别与两盒旧纯度同用时的名义总风险上端为 .07、.04；合用三组为 .08。只在四格 \(d=1\) 另引主控独立分母上端 \(5.101674\,10^{-6}\) 时，再付 .025。热化充分、稳态及整链误差模型均是统计解释的前提。浮点计算另留 \(2\,10^{-11}(1+B)\) 的工作裕量。矩阵花费在整个同时保护的矩区间上按有理数检验。

**原帧格式。** 主档两块数组大小均为 \(16\times12\times53\)。首两列为场指纹，随后是 \(d=1,4\) 的分母和三条原配对、同一坐标的 \(C_{11},C_{12},C_{22}\)。每个切口另存旧矩形差、旧符号均值和两支各四列 \((F_1,F_4,\bar g_1,\bar g_2)\)。独立档两块均为 \(16\times12\times29\)。指纹和三项原读者成本之后，各切口保留先同坐标配对及先切向平均配对的两个完整三角矩阵。所有短矩形位置、方向、归一和独立支的乘法顺序见原程序。
