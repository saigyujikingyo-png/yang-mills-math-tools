# 从两次全迹到三向空间预测

2026 年 12 月 3 日 · 工具卡 odd-band。这里给出研究推导、有限原场回放和反向对照。**尚未在四维各向同性 Wilson 的固定物理尺度上证明全迹门槛或无界晚阶响应。**

|要回答的问题|本轮交付|保留的条件|
|---|---|---|
|一个参考盒能否控制无界倍增|[两次热迹](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/PURITY.md) 给 \(Q\ge75/76\) 时格能量下端 \(\log2/n\)，较弱版本 \(Q\ge43/44\) 也有正下端。另给分离四点的热圆误差|全物理迹、每个方向的同一作用、相容的 \(an\) 和极限|
|小高斯标签如何按真实源计费|[球谐极值](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/MIRROR.md) 给两档单边上端 .038319714 和 .035930250，指定根连通簇尾底数低于 .401。给出镜像条件差及不对称反例|同一辅助切口、真实平方权、不能直接控制好区域的软方向|
|怎样降低立方体配对误差|[三轴成组](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/CUBE.md) 复出八个角点，保持 \(2/5\) 及 \(1/(4b^2)\) 的一档将绝对行和从 12.2772 降至 8.8976。另两档给 .264 或 .28 除以 \(b^2\)|固定 \(t=j^2h,\ R=bjh\)，同一径向物理源。预测份额或直接差分下界仍待证|
|只有一条宽带怎么办|[七阶行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/SLAB.md) 同一 \(3/5\) 预测份额给 \(h\Delta>.14\)|试词只读两片，保留整个逆卷积费用|
|如何组合时间与空间|[同源乘积](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/PRODUCT.md) 复核 W2，给全偶周期上端、共享 Gram、反向传播预算和可收缩时间区间的判据|空间与阶数仍增长，匹配逐行完成，不能交换极限|
|有限矩能否隐藏无隙尾|[自由应力对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/FREE.md) 对指定窗，前 30 个 G 有相容的有限正谱，第 31 个排除。去等能差的另一行到第 34 个|只对这个一维矩问题，未给 Wilson 物理符号|

## 用法和数据

在项目或 ZIP 根运行。复核程序只读，Python 需要 NumPy 与 SciPy，Lean 4.32.0 可选。去掉末尾的 --lean 可只核 10 份报告。24 条 Lean 结论是标量恒等式和门槛算术，未形式化算子论、原作用估计或连续极限。

~~~sh
D=math_tools/handoffs/2026-12-03/odd-band
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --lean
python3 -B "$D/radial.py" --ball 2.299188 2.299188
python3 -B "$D/cube.py" --profile budget --geometry 4 12 12 12
python3 -B "$D/slab.py" --geometry 4 18
python3 -B "$D/row.py" --level 1 --flat upper
~~~

[输入清单](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/odd-band-2026-12-03/research/odd-band-2026-12-03/math_tools/handoffs/2026-12-03/odd-band/inputs.json) 固定 24 项。上游 26d4ff55、809c9b9d、242b63e4 三份公开包已独立解压复核，其固定 SHA256 分别为 d05389ad6e02d50b4d41427d33d56caa4d479691c3f6c5e62c6930dbf0b52942、68c32cb55a7391e1ca9d51c33d9ec719e80e9f3a239bc7a3987f9e91bfeea890、7fc5852c9a203d160813f8105450f228f41921217c764d153ec06facd85f385c。两份本轮原场程序均用同一批 8 链 × 2 份，不能当作两次独立证据。所有成组行保留同帧交叉费用。没有生成新链。

## 来源、方法及下一次验收

* 6 PRO 合作讨论提供四维倍增、首步标定、高斯半步指数界及条件预测接口的问题。这里只收录重推和新增内容。[二维原稿固定版](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex) 的有限体积文件核对至 blob 303a8f45aeb4a3572c89861feb65ab973b535a67。四维起点的实际迹值须另证。
* [Anthropic 公开的模自举研究记录](https://www.anthropic.com/research/claude-black-hole-physics)把数值模式和检验类极限分别处理。本轮把这一做法用于自由应力的矩分离，构造通过前三十项的正谱，再独立用有理行证伪第三十一项。没有从报道推断内部计算过程。
* [Bailas、Hashimoto 与 Ishikawa](https://arxiv.org/abs/2001.11779)用平移 Chebyshev 从欧氏配对重建平滑谱量。这里在假定谱窗上限制多项式、在外侧放大违例，并付交错系数成本。该文不提供极限符号。球谐使用 [DLMF 10.32.2](https://dlmf.nist.gov/10.32#E2)。沿用 12 月 3 日公开来源扫描，没有引入扭曲紧化、不同作用或其他模型的质量下端。

下一步优先在同一来源、校准和时间几何上测 budget 的成组配对与原八角点行。若转向内臂重抽，保留对面截面、全部时间边和原外弧权；若用高斯簇排除坏区，先给出同一源的镜像像空间表示。全迹线则先检验同一空间盒两次全迹的可得性，保护遗漏热权。任何一路通过都须把截止与物理尺度保持到后续极限。
