# 普通热圆的空间扣除与两环梯度估计

2026 年 12 月 3 日 · 工具卡 orbit-angle。两个输入分别为[主控普通热圆](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8ec3131da473eab6102e8339db4ae752ec783467/research/axis-orbit-2026-12-03/math_tools/handoffs/2026-12-03/axis-orbit/README.md)和用户提供的两环角向讨论。两条结果服务于不同的待证不等式，不把二者相加。

## 1　实际普通热迹怎样扣

[净损失推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/ORBIT.md)复核了同一对片的变分方向。偶平移群上的非零动量最低重数依其坐标可取 6、8、12、24、48。粗网格角点 (3,3,3) 需要 **8 重**。按这五档，12 格起点分别可用 .329、.371、.427、.511、.583。细格极限行分别为 .170、.196、.232、.290、.343。原判据的常数 .03158、.032217 保持。带符号空间乘子要加逐轨道的保护系数，正文给出省略它会失败的有理反例。式 (5) 把前缀上界与新得分放在同一条原样本上，保留全交叉成本。

[同帧统计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/AUDIT.md)按 32 条冻结链重新生成 12288 帧，全部种子输出散列相同。原验收 \(D_H\) 下端 .0038094055。分档后的粗格**回溯**扣除下端 .0015512844，原 .329 倍扣除下端 .0012532944。均用原训练，不增加样本。24³×12 的旧留出结果仍跨零。没有与旧 24 根前缀拼事件，完整净损失尚未过线。

## 2　两环角向估计能控制哪些权

[有符号波与梯度](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/ANGLE.md)以原 Wilson 正核控制两个私有边。写 \(b=1+3\beta\)，\(w=P^{n+1}f\)，\(M_n=\|P^nf\|^2/\|w\|^2\)。两个同基点环的交换子亏额 \(\chi\) 和角向矩阵最小特征值 k 分别满足
\[
 E_{|w|^2}\chi\ge (2b^2 M_n)^{-1},\qquad
 E_{|w|^2}k\ge (2b M_n)^{-1}.
\]
在转来材料的 \(\beta\le3,\ c_0/c_2\le2\) 假设下，同一原波所有阶可用 **1/400、1/40**。首步矩比是输入。

[双臂时间损失](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/BRIDGE.md)中，用 \(\Gamma_g=P|g|^2-|Pg|^2\) 作权则连首步比都可省去。只要 \(E\Gamma_g>0\)，在 \(\beta\le3\) 下的两项下端为 **3/121、1/20**。这里只控制时间损失分布，没有给它在源范数中的比例。

对实际 \(\xi=\nabla Pg\)，若 M 是私有边混合导数平方和除梯度平方和，角向矩阵能量除梯度平方和至少为 \(1/(M+18\beta+3)\)。[式 (7)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/ANGLE.md)给出同一真空三臂的无偏读法。[式 (10)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/orbit-angle-2026-12-03/research/orbit-angle-2026-12-03/math_tools/handoffs/2026-12-03/orbit-angle/BRIDGE.md)另有不用混合导数的比较，保留体积余项和路径长度。实际 M 的一致上界、空间能量与物理时间损失的比较、统一连续正率均未获得。

## 离线复算

在解压根或项目根执行，Python、NumPy、SciPy 和 Lean 4.32.0 可复核 14 项输入、5 份报告和 30 条标量算术。Lean 部分没有形式化测度论、谱论或统计前提。

~~~sh
D=math_tools/handoffs/2026-12-03/orbit-angle
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --replay --jobs 3
~~~

第二条从公开种子重建 32 条链，要求 g++、兼容浮点环境和原编译选项。仅临时目录写入。另加 --old 可比对两档更早的留出记录，需要原工作树中未随包分发的特征压缩档。发布包提供逐链结果和上游输入散列。转来材料只作理论来源，未转发原附件。
