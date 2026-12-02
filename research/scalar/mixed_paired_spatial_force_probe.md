# 原四维周期格上整个空间和的随机弦边均力

取 \(L=12,m=6,\beta=2.299188\)。空间生成树以后共有 \(N=3457\) 条弦边。每个普通外根独立均匀抽一个序号 \(e\)，已读边集 \(\eta\) 包含整棵树及先于 \(e\) 的弦边。真实热圆给 \((x,\eta)\)，另一独立热圆给 \(x'\)。固定目标边为独立 Haar 的 \(u\)，保留其余未读链接为动态。这个随机选择对所有弦边计数，每个位置有自己实际的前缀。[实际选边设计](mixed_paired_spatial_force_probe_data/design.md) · [空间树顺序及双向熵公式](mixed_paired_spatial_harmonics.md)

令 \(p,q\) 为相同 \(\eta\) 配 \(x,x'\) 时的单边条件密度。写
\[
 F(x,\eta,u)=\Pi_{T_uS^3}\,E[H_e\mid x,\eta,Y_e=u],
 \qquad {\cal W}=E_{e,\eta,x,x',u}|F(x,\eta,u)-F(x',\eta,u)|^2.
\]
\(H_e\) 是原作用中该边的完整六面源，含 \(\beta\)。对单边局部指数权求导即得 \(\nabla\log(p/q)=F(x,\eta,u)-F(x',\eta,u)\)。两端条件律的几何插值 \(p^tq^{1-t}/\int p^tq^{1-t}\) 的密度处处至多 \(c_\beta=e^{6\beta}/z(6\beta)\)，因为其对数在单位球上有凸延拓且梯度不超过 \(6\beta\)。插值对数配分二阶导数给 \(\mathrm{Var}_{p_t}\log(p/q)\)，由三球 Haar Poincaré 不等式上控为 \(c_\beta\int|\nabla\log(p/q)|^2/3\)。有向 KL 为乘以 \(t\) 后在 \([0,1]\) 上的积分。对原双向熵采用两张远片的有向条件表示，因此
\[
 \mu\le \frac{N c_\beta}{6}\,{\cal W}
       =38059.254\ldots\,{\cal W}.
\]
此前用只固定一个远片与释放远片的两方向比较时，计算对象和系数另有定义。[两种比较的强耦合证明](mixed_paired_spatial_block_entropy.md) · [条件平均力的原始文献](https://arxiv.org/abs/1504.02152)

本格六步充分预算为 \({\cal W}<2.8451\times10^{-6}\)，对应均方根约 \(0.001687\)。为去除直接将带噪声均力平方的正偏差，对每个外根、每个配片运行两份条件独立的内部克隆。令 \(D_c\) 为第 \(c\) 份克隆中两种远片的均力之差，用 \(D_0\cdot D_1\) 估计真正均力差的平方。每份256次预热，正式384次完整扫，24个外根共73728个矢量记录。单克隆直接平方分别给 \(0.6862\pm0.0923,\ 0.5059\pm0.0715\)。交叉点积降到 **\(0.02602\pm0.04678\)**，双侧95%工作区间 \([-0.07075,0.12278]\)，单侧上端 \(0.10618\)。生产前后半得到 \(0.06442,0.00023\)。数据还分辨不了所需量级。若各条件链已平衡，点积在条件期望下无偏；此处的有限预热仍影响解释。[完整读数](mixed_paired_spatial_force_probe_data/results.json) · [四维热浴](mixed_paired_spatial_force_probe.cpp) · [克隆分析](mixed_paired_spatial_force_probe.py)

在有已知谱隙的二维原 Wilson 对照上，\(c_\beta\) 的增长甚至能让同一判据随细化发散。改用真实条件密度后，全细化序列可严格过线。这促使四维实格也直接积分条件密度，并用彼此独立的概率密度差测同一空间和。[二维严格反向校准](mixed_paired_spatial_force_calibration.md) · [四维有界亲和损失](mixed_paired_spatial_affinity.md)
