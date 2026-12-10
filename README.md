# 孔径片的近轴像面标定

采用一维横向归一化光束和同一探测器。settings.csv 给出波长、硬边孔径的半宽、正向工作距离等输入；入射场是以中心为零的高斯振幅，束宽按 settings.csv。reference.csv 给出像面位置 x 与独立参考复振幅及光强。sensor.csv 是实际像素宽度、读数单位以及线性动态范围。sample.csv 是三个位置的参考光强，供核对改变工作距及孔径后窗边和中心读数的不同变化。

使用 Linux、支持 C++17 的编译器和 CMake 3.16 或更新版本。CMake 配置后构建 fixture_probe。CTest 可运行两组资料的读数核对。也可直接调用 fixture_probe 并传入 cases 下任意一份 sample.csv，程序会按资料中的量纲列出对应观测。资料均为合成记录。

work_order.csv 给出用户希望继续使用的工作距离范围及探测器阈值。exposure.csv 提供该探测器可以独立更换的曝光档及绝对读数误差，读数单位与 sensor.csv 相同。prior_use.csv 是按原孔径、探测器和曝光所签收的观测档。公开的独立参考集中校准一条近场和一条较远距离的强度剖面。
