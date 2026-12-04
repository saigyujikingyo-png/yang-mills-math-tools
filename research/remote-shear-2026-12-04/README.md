# 三时间 Wilson 剪切的空间响应

上一轮同一份旧读数在两个盒均容许遗漏 \(c_\star=(1/256,-11/64,1)\)。这轮固定三个未来平移、旧空间面 \(A\)、观测区 \(J\) 和母波 \(m(c)\)，直接检验 \(V(c)=\|(\mathbb E[\cdot|J]-\mathbb E[\cdot|A])m(c)\|^2\) 相对于 \(D(c)=\|m(c)\|^2\) 的份额。三列是同一磁剪切向未来平移一、二、三格的条件期望。

**同侧新增试词。** 在普通各向同性作用、\(\beta=2.299188\)、288 层时间圆的近墙，于新增两层上取相邻平行空间绕圈的迹乘积，再取两方向之差为 \(Q\)。旧面上相应的切向词记为 \(h\)。两盒各 32 条新链共 2048 帧。四格的 \(Q-h/2\) 对 \(c_\star\) 的联合工作区间为 \([26.42,53.91]\,10^{-6}\)，六格为 \([-2.98,5.43]\,10^{-6}\)。扣除预定的半把旧词只是一把尺规。三平移比较另行扣除全部旧面条件预测，取得四格固定方向的正下端。绕圈长度随盒长变化。[冻结几何与风险预算](math_tools/handoffs/2026-12-04/innovation41/DESIGN.md) · [响应与费用](math_tools/handoffs/2026-12-04/innovation41/report.json)

**近墙的全三列复核。** 在同一新档上另作回溯检验，对两盒各四把冻结读者的十二个带符号坐标整体保护，再检验三把近墙读者的三列能否同时失明。四格最小奇异值平方大于 \(3.2336\times10^{-14}\)，连同同源分母、成本及原树比较，所有复系数均有 \(V/D\ge2.4036\times10^{-135}\)。此项另计的名义失败上端 .016610，使用平衡且同协方差的独立高斯链均值近似。六格有精确秩二表落入本盒读数区域。矩阵预条件从数据选取，统计保护作用在整个响应矩阵。单方向预登记和全矩阵回溯分开使用。[近墙全矩阵与统计口径](math_tools/handoffs/2026-12-04/innovation41/RANK.md) · [六格可行表和四格费用](math_tools/handoffs/2026-12-04/innovation41/rank.json)

**原两墙全三列。** 保留近墙磁剪切、矩形剪切，再用对径墙上同一种磁剪切，其正反热跃迁限制了第三行所有可能方向。原短时矩下端与三行行列式合给 \(V\succeq\eta D\)。上轮联合 .05 工作事件在两盒分别给 \(\eta=1.045553\,10^{-511}\)、\(7.056790\,10^{-676}\)。另一次使用历史 48 链的工作事件单独核算。固定 \(c_\star\) 的对径响应至少为 \(213W_{141}/(256\sqrt L)>0\)，该式有无采样的原作用证明。固定空间盒令时间圆趋于无穷，第三把读者的这个配对趋零。[三列证明与原数据事件](math_tools/handoffs/2026-12-04/temporal41/PROOF.md)

**同盒真正的时间真空。** 在 \(t=0\) 的三张旧面平移之外，再读 \(t=-1,-2,-3\) 的局部磁剪切平面平均。这三把读者与源的配对矩阵正好等于同源 Gram 除以 \(\sqrt L\)。原单墙比较和已核真空 Gram 给两盒全三列的新增份额分别大于 \(5.2696\,10^{-85}\)、\(1.8580\,10^{-156}\)，每盒历史真空工作事件名义失败 .040。这里扩大了观测的时间支撑。要收回到等时近墙，需要另证同源空间条件预测残差上端。[短带证明与缺项](math_tools/handoffs/2026-12-04/remote-shear/PAST.md) · [独立审核](math_tools/handoffs/2026-12-04/ir41-audit/SINGLE_WALL.md)

**空间几何读质量。** 对已匹配的同相横向应力，分离点旋转协变和正谱给每个固定阶的极限 \(tQ_{\ell+1}/[(2\ell+1)R^2Q_\ell]\to m_*\)，\(Q_\ell\) 是同一传播波的空间差平方。裸格空间周期本身有可精确扣除的底数。瞬时点磁剪切另有体积一致、随传播格步衰减的原 Wilson 确定性超额。三盒独立的 clover 试验在六、八格 \(k=2\) 分辨出超过周期底数半单位的信号，\(k=3,4\) 均未分辨。[物理相邻矩](math_tools/handoffs/2026-12-04/remote-shear/SPATIAL.md) · [原格严格界](math_tools/handoffs/2026-12-04/remote-shear/LATTICE.md) · [三盒实测](math_tools/handoffs/2026-12-04/remote-shear/MEASURE.md) · [双向误判与对照](math_tools/handoffs/2026-12-04/ir41-audit/README.md)

第 265 阶段同根重算的细格全费用工作上端为每弦预算的 **20.91174246** 倍。这个上端仍不能支付旧亲和度路线。当前路线须在增大的时间源表和固定物理支撑上，控制最弱方向的同比份额，再将各固定行匹配到指定相。[从空间响应到时间收缩要付的量](math_tools/handoffs/2026-12-04/remote-shear/RESPONSE.md)

复算使用 Python、NumPy、SciPy、SymPy、mpmath。重新从种子生成原帧另需 C++ 编译器，并给重建程序一个新目录。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/remote-shear/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/remote-shear/past_check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/temporal41/check.py --raw
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/innovation41/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/ir41-audit/check.py --archive
~~~

