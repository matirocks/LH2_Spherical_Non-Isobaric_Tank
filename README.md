# LH2_Spherical_Non-Isobaric_Tank
A model for the pressurization of non isobaric spherical LH2 tanks, using a 1D model for both liquid and vapor.

In the present day, day utilization of new clean energy is the main focus amongst engineers. In the year 2007, according to Linde Engineering [1], there was an installed capacity of approximately 600 Billion Nm3/year worldwide. Due to this, a precise focus has been implemented in H2, thanks to it's properties it allows it to be an energy carrier [2].Thanks to this, we need to be able to transport it in the most efficient ways. There are several ways to transport it, e.g. compressed, liquefied and in other chemical compounds (such as NH3) [2]. This particular code was designed for cryogenic, liquefied H2. This can be particularly tricky due to the excess of Boil-Off Gas (BOG) which, if the tank does not have an exit valve, comes with a pressurization problem [3]. It is also important to note the geometrically different tank possibilities. There are 3 main tanks: vertical cylinder, horizontal cylinder and spherical. The importance of knowing which one to use relates directly with the BOG, as this translates into either problems with pressure or losses (if the tank is isobaric) [4].

Now the main problem with spherical tanks is that they are rarely used. Due to this, by reviewing CryoEvap.jl, the code uses a similar approach, where the pressure is derived among the different equations that restrict it, so as not to calculate dP/dt directly, which could result in a more expensive model. The main problem with CryoEvap.jl is precisely the geometry, thanks to the fact that it uses a cylindrical geomtetry instead of a spherical. This makes it so that the thermodynamics and the calculations of BOG, temperature, volume and height of the liquid are all different, not just the transversal area. This complicated things due to the fact that everything depended on the height of the liquid which in turn depended on everything else. This problem was mended by using the approach of CryoEvap already mentioned.

In the file Tank Pressure.jpeg, you can find the main results for the pressurization and the rate of pressurization with respect to time.


## Bibliography
[1] Wawrrzinek, K.; Keller, C. Industrial Hydrogen Production & Technology, 2007.

[2] Berstad, D.; Gardarsdottir, S.; Roussanaly, S.; Voldsund, M.; Ishimoto, Y.; Nekså, P. Liquid Hydrogen as Prospective Energy Carrier: A Brief Review and Discussion of Underlying Assumptions Applied in Value Chain Analysis. Renew. Sustain. Energy Rev. 2022, 154, 111772. https://doi.org/10.1016/j.rser.2021.111772

[3] Huerta, F.; Vesovic, V. A Realistic Vapour Phase Heat Transfer Model for the Weathering of LNG Stored in Large Tanks. Energy 2019, 174, 280–291. https://doi.org/10.1016/j.energy.2019.02.174

[4] Çetinkaya, S. A.; Korkmaz, S. A.; Bimbo, N.; Afshan, S. Advancements and Challenges in Liquid Hydrogen Storage Tank Design for Maritime Applications. Energy Storage 2026, 8 (5), e70475. https://doi.org/10.1002/est2.70475
