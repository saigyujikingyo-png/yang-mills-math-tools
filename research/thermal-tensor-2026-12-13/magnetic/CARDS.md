# 空间磁面、信息和旋转的独立工具卡

复算命令从本目录运行。卡片中的正向结论以各自的输入为前提。

### magnetic-box · 盒内确定性扰动和同时起点

**性质**　独立分析推导，附具体有限核验

**所需假设**　同一真实条件律，固定外部，只沿活动边升起投影方向，逐原状态重新计算树框架。

**可得结论**　(P5) 平移全部有效高斯方向，付重算框架误差，(F6) 去掉任意缓变调和项。

**正向衔接**　给一个或多个物理时间层的联合分类测试。

**怀疑派核查**　先固定扰动才可换元。邻盒要给共同外部后才独立。每组投影维数有限。

**反例或否证条件**　改成按原状态自行选平移而漏 Jacobian 会错。在对照脚本中用反号直接反推旧树一般失败。

**复算入口**　python3 -B incidence.py && python3 -B frame.py

**待补或适用边界**　未得指数格步的高斯误差控制。

原稿　[FOURIER.md](FOURIER.md) · [PACKET.md](PACKET.md)

代码与证书　[incidence.py](incidence.py) · [incidence.json](incidence.json) · [frame.py](frame.py) · [frame.json](frame.json) · [proof.py](proof.py) · [proof.json](proof.json)

对照　[Chatterjee](https://arxiv.org/abs/1602.01222) · [Brennecke](https://arxiv.org/abs/2511.07297)

### magnetic-electric · 固定电层的非交换旋转与最小二阶表示

**性质**　独立分析推导，附具体有限核验

**所需假设**　同一真实电核，协变差与固定时边钉。另行给无倾斜独立电核、平坦环和完整磁权三个适用域。

**可得结论**　(E1)–(E2) 逐端点成立，(R1) 给平坦二阶代价的最小值，(E5) 为真实协方差入口。

**正向衔接**　先在原同一端点比较一次与二次得分，测量或界定所有交叉。

**怀疑派核查**　磁倾斜时单边得分不能直接按独立 (E4) 收费。全局共轭会消去单色响应。

**反例或否证条件**　删平行运输后 140 组非平坦矩阵全部失败。阿贝尔周期性也能给单一 1/L 导数上端。

**复算入口**　python3 -B ward.py && python3 -B angular.py

**待补或适用边界**　三维没有该表在二维的对数节省。

原稿　[ELECTRIC.md](ELECTRIC.md) · [FLAT.md](FLAT.md)

代码与证书　[ward.py](ward.py) · [ward.json](ward.json) · [angular.py](angular.py) · [angular.json](angular.json)

对照　[经典自旋的旋转换元](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex)

### magnetic-information · 共享信息与有符号秩的容错下界

**性质**　独立分析推导，附具体有限核验

**所需假设**　同一真实两栏检验。误差为总质量一的总变差距离，允许固定小于一。

**可得结论**　(I2)–(I3) 给共同信息加剩余项与有符号秩对数的体积价格，(I4)–(I6) 用真实热迹给上端。

**正向衔接**　将有限字母表、整片和正生成器放在同一误差下比较。

**怀疑派核查**　两边缘都按绝对值截断。热迹两点必须是同一转移。

**反例或否证条件**　少量高尖峰可毁掉未经截断的平方范数，正负项的范数不可用总质量一代替。

**复算入口**　python3 -B proof.py && python3 -B quadrature.py

**待补或适用边界**　同阶判断 (I7) 另依赖第 62 轮短距展开。

原稿　[INFORMATION.md](INFORMATION.md)

代码与证书　[proof.py](proof.py) · [proof.json](proof.json) · [quadrature.py](quadrature.py) · [quadrature.json](quadrature.json)

对照　[第 97 轮原坐标](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md) · [第 62 轮短热迹](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/THIN.md)

### magnetic-lie · 在一张片上只读李括号

**性质**　独立分析推导，附具体有限核验

**所需假设**　两个面在共同框架中居中并用同一个空间表，代数非阿贝尔。

**可得结论**　(L1) 在非阿贝尔组保留近层价格下端，在阿贝尔组逐场为零，(L2) 为 SU(2) 标定。

**正向衔接**　对照相同价格机器在两类群的差别。

**怀疑派核查**　居中处理半步相位，高斯只在单点两方向独立。

**反例或否证条件**　三个独立无质量高斯色可复现同一括号统计，不能从它判质量。

**复算入口**　python3 -B angular.py && python3 -B proof.py

**待补或适用边界**　仍需约束作用里的非交换项。

原稿　[BRACKET.md](BRACKET.md)

代码与证书　[angular.py](angular.py) · [angular.json](angular.json) · [proof.py](proof.py) · [proof.json](proof.json)

对照　[经典自旋的旋转换元](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/rotation.tex) · [第 97 轮原坐标](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md)

### magnetic-move · 只看规范轨道的近层检测

**性质**　独立分析推导，附具体有限核验

**所需假设**　各向同性紧矩阵群真圆，(M1) 的增长格步，三空间与两种时间周期各自够大。

**可得结论**　(M2)–(M3) 真配对与独立配对的错误概率指数至少为 cV/r³，近层改动量按场后选仍收费。

**正向衔接**　对原场换序先检查是否留下了这些位置的规范不变幅度。

**怀疑派核查**　给 (M6) 保留整圆。只限制实际动作保留的近层，不上控理想五端。

**反例或否证条件**　把近层和中心一同换走就改变检验。散度很小的非平衡步骤仍可有逆幂坏质量。

**复算入口**　python3 -B proof.py && python3 -B incidence.py

**待补或适用边界**　物理固定厚度与有效常数。

原稿　[MAGNETIC.md](MAGNETIC.md)

代码与证书　[proof.py](proof.py) · [proof.json](proof.json) · [incidence.py](incidence.py) · [incidence.json](incidence.json)

对照　[第 97 轮原坐标](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eae00aba0424af54cbf105bd3c5993a643361627/research/physical-positive97-2026-12-13/math_tools/handoffs/2026-12-13/physical-positive97/LOCK.md)

### magnetic-sums · 有符号替代的成本与系数放大

**性质**　独立分析推导，附具体有限核验

**所需假设**　同一概率目标的多个实现，允许不同辅助布局，验证每一项输出总变差的上端。

**可得结论**　(A3)–(A5) 项数、最大网络价格及负系数放大量的联立下端。

**正向衔接**　用于校正词展开前检查是否接受得了最坏独立舍入误差。

**怀疑派核查**　事件针对不同项单独选。保留公共部分后才可分配给各实现。

**反例或否证条件**　已知大数相消的代数关联时，独立最大误差不能用作实际误差下端。

**复算入口**　python3 -B angular.py && python3 -B proof.py

**待补或适用边界**　不提供完整算术退化的谱点。

原稿　[ADDITION.md](ADDITION.md)

代码与证书　[angular.py](angular.py) · [angular.json](angular.json) · [proof.py](proof.py) · [proof.json](proof.json)

对照　[欧氏张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116) · [算术张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L391-L480)

### magnetic-width · 欧氏放置的多时间网络

**性质**　独立分析推导，附具体有限核验

**所需假设**　等距离完整时间圆，(W1)，每个跨位置共享指标只计一次，所有额外标签都需计入。

**可得结论**　(W3) 输入网络价格的双边界。下端容许实符号，上端用真实热核的非负求积。

**正向衔接**　筛查以时间表为输出的短距张量压缩及其多个独立副本。

**怀疑派核查**　每个切割取匹配，独立复制跨侧，绝不能把同侧内部也换成独立。

**反例或否证条件**　共享同一个标签的三点与三个独立标签价格不同。二点的时间环要算两段。

**复算入口**　python3 -B proof.py && python3 -B quadrature.py

**待补或适用边界**　上端依赖实际热迹，没有倒推出热迹。

原稿　[WIDTH.md](WIDTH.md)

代码与证书　[proof.py](proof.py) · [proof.json](proof.json) · [quadrature.py](quadrature.py) · [quadrature.json](quadrature.json)

对照　[欧氏张量几何](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L21-L116) · [第 62 轮短热迹](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/variance62/THIN.md)
