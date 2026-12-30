# Narration script


## Part 1: A key from chaos (starts at 00:00:00)


### A key from chaos  [00:00]

This film is about a chip that takes a secret key from chaotic light. In this first part we ask what a device key is, how a game of billiards can give one, and what the design can promise and what it cannot.


### Before we begin  [00:13]

First, a plain statement. Everything in this film is theory and simulation. No chip has been made, and nothing has been measured. Every result is proved or computed, and some inputs are assumed. The work is by Advay Koranne, who did it as a student at Catlin Gabel School, and Sandeep Koranne, a Technical Fellow at Siemens. The idea and the first simulations date from two thousand and eighteen.


### A stored key and a device key  [00:39]

The usual way to keep a secret key is to store it in memory. But a key that is stored in memory can be read from memory. A device key avoids this. The chip does not store its secret. It measures it, when it is needed, from the small errors that manufacture leaves in every chip. After use the key can be erased, and measured again the next time.


### The proposal of 2018  [01:01]

The idea began with a game of billiards. A particle moves in a hexagon with a round disc in the middle. It flies straight, and at every wall the angle of reflection equals the angle of incidence. Each time it hits the wall, we read its position along the wall as a number. That was our proposal of two thousand and eighteen for a generator of random numbers.

In nineteen seventy, Sinai showed that obstacles which curve outwards make such motion chaotic. Two paths that start almost together are soon far apart.

Light also travels in straight lines, and reflects like the particle. So the proposal was to build the billiard on a chip: a laser, mirrors, and a scatterer in the middle.


### Why chaos suits a key  [01:46]

Now the step from random numbers to a key. What makes the path unpredictable also makes it sensitive to the exact shape of the walls. Here one ray starts in two tables. In the second, the disc is larger by one part in a thousand. At first the paths agree. Then they part, and soon they have nothing in common. A device key needs just that. Two chips of the same design, whose walls differ by nanometres, must give different answers. This is a picture with rays. Light is a wave, and for waves the argument needs more care. Part five gives it.


### Never repeating?  [02:23]

One caution about the words never repeating. For the ideal billiard, with exact real numbers, almost every path never repeats. In any computer, numbers have finite precision, and every computed path repeats in the end. And the raw positions can be predicted: two of them in a row fix the whole path. So the billiard alone is not a secure generator. The chip does not use it as a generator at all. In the cavity, light lasts for only about eight reflections.


### How the device works  [02:52]

Here is the device in one picture. A laser feeds a flat cavity, sixty micrometres across, through six openings.

Inside, the light is reflected by the walls and by the disc, and mixes. It leaves through ten other openings, where its amplitude and phase are measured.

Six inputs and ten outputs give a matrix of sixty complex numbers. We call it H. A second chip of the same design has a different matrix, because its walls differ by nanometres.


### Enrolment, and the key again  [03:22]

The key is made in two steps. The first happens once, when the chip is put into service. It is called enrolment. The chip measures its matrix, rounds every value to a whole number, and hashes the whole numbers into the key.

It gives out only helper data. They say how far each value was from its whole number. The helper data are public, and are stored outside the chip.

Later, after each power up, the chip measures the matrix again. The values have moved a little. With the helper data, every value is rounded to the same whole number as before. So the same key returns. And the key itself never leaves the chip.


### The design in numbers  [04:01]

Now the numbers of the design. We prove that the disc meets every ray if and only if its radius is at least three quarters of the side. We take zero point seven six.

The side of the hexagon is thirty micrometres, and the radius of the disc twenty two point eight. The light has a wavelength of nine hundred and forty nanometres. It travels in a film of silicon nitride, and the walls are mirrors of copper.

How much secret do the walls hold? Suppose they are rough by one nanometre, and the corners are displaced by five nanometres. Both values are assumed. Then one cavity holds at most two hundred and six secret bits. A simple code keeps about fifty three of them. So a key of one hundred and twenty eight bits takes four cavities, and their errors must be independent.


### The chip, drawn and simulated  [04:50]

We laid out such a chip. It measures three point five three by three point one nine millimetres. Four cavities share one laser and ten receivers. This is a drawing from the design file, checked by software. It is not a photograph.

Around it we propose a package with three dies: the photonic chip, the laser, and a control chip. The picture says proposed, and that is meant. No such chip exists.

The control chip is written in Verilog, and its driver in C. Both run against a model of the photonic chip. In this simulation the device makes the same key again at minus forty and at eighty five degrees Celsius, in twenty seven point four milliseconds. It rejects another chip, and it rejects helper data with one changed bit.


### Three ways to use the chip  [05:40]

A cavity with a fixed input gives a fixed output. So where does the uncertainty come from? As a device key, the uncertainty comes from the errors of manufacture. This is the main mode. As an entropy source, the signal is switched off, and the same receivers measure shot noise, the quantum noise of light. A third mode, a generator run from a secret seed, has no advantage over software, and we do not use it.

What is new here, and what is not? A generator from a Sinai billiard, in software, was published in two thousand and seventeen. Chaotic cavities on chips are not new either, and neither is a device key taken from one. Our claim to be first is narrow. To our knowledge, this is the first design of a photonic chip whose cavity is a Sinai billiard in the strict sense: a polygon with one central disc, and a rule for the size of that disc.


### Three strict limits  [06:31]

The design has three strict limits. One. The laser and the cavity must agree in frequency within about three gigahertz. Otherwise the key does not come back. Two. The raw readings must stay inside the chip. The cavity is linear, so its outputs for six inputs reveal it. Three. The chip must not tell how well helper data of the host's choice fit. A host that may try again and again would learn too much from that answer.


### Map of the film  [06:57]

Here is the map of the film. Part two gives the mathematics of billiards. Part three proves the three quarter theorem, and chooses the disc. Part four asks how good the billiard is as a generator of random numbers. Part five goes from rays to light. Part six designs the photonic chip. Part seven counts the key: its secret bits, and how it returns. Part eight shows the control chip, the security, and what remains to be done.


### What to remember  [07:24]

A device key is not stored. The chip measures it from its own manufacturing errors. The cavity is a Sinai billiard with six inputs and ten outputs, and the key is taken from its matrix of sixty complex numbers. One cavity holds at most two hundred and six secret bits under assumed errors, a simple code keeps about fifty three, and a key of one hundred and twenty eight bits takes four cavities. And all of this is theory and simulation. No chip has been made.


## Part 2: Billiards: the mathematics (starts at 00:07:55)


### Billiards: the mathematics  [00:00]

Part one promised a key from chaos. Here is the mathematics behind it: the rule of the billiard, the coordinates in which to look at it, and what a disc in the middle changes. At the end, one number measures the chaos.


### One rule  [00:14]

A point moves in a straight line, with speed one. When it meets a wall, it is reflected, and the angle of reflection equals the angle of incidence, both measured from the normal to the wall. No friction, no spin. This one rule is all the physics of the billiard.

The table of the paper is a regular hexagon with a disc in the middle. The point bounces off the six walls and off the disc, and never comes to rest.


### Birkhoff coordinates  [00:41]

We do not need the whole path. Two numbers at each collision with the wall are enough. The first says where: the distance along the wall from a fixed corner, divided by the perimeter. It is called u, and lies between zero and one. The second says in which direction the point leaves: the sine of the angle to the normal. It is called p, between minus one and plus one. So one collision is one dot in a square.

These are the Birkhoff coordinates. With them the billiard becomes a map from one dot to the next. Each time the point on the left meets a wall, the square on the right gets one more dot. Collisions with the disc are not recorded; they act between two dots.

Now the table of the paper, and three thousand collisions with the wall. The dots fill the square evenly. The map keeps area: a patch of the square may be stretched and folded, but its area stays the same. So if the motion is ergodic, which means that one orbit visits every part of the square in proportion to its area, then u is uniform and p is uniform, without any correction.

The angle itself is not uniform: directions near the normal are common, grazing ones are rare. Only its sine is evenly spread. That is why the poster of twenty eighteen read its numbers in these coordinates.


### How far between two collisions  [02:00]

How far does the point fly between two collisions, on average? There is an exact formula. Take pi times the free area of the table, and divide by the length of its boundary: the six walls and the circle of the disc. For the empty hexagon this gives one point three six sides. At a radius of zero point seven six the mean path is zero point two three sides: collisions come about six times as often. The simulation of the paper agrees to two parts in ten thousand.


### The empty hexagon  [02:29]

First take the disc away. Then there is a trick: do not reflect the path at the wall. Reflect the table, and let the path run straight on into the mirror image. Wall after wall, the orbit becomes one straight line across a pavement of hexagons. The folded path above and the straight line below are the same orbit.

The copies come in only six orientations: the six colours. So the folded orbit can take only six directions; all legs of one colour are parallel. For a source of numbers this is poor: the coordinate p takes the same six values, again and again.

For this hexagon a theorem of Veech says that every direction is of one of two kinds. In the directions of the triangular lattice every orbit closes, unless it runs into a corner. There are only countably many of them. In every other direction an orbit that misses the corners never closes: it comes close to every point, and spends equal time in equal areas. So even without a disc, almost every orbit never repeats.

But never repeating is not the same as random. Send two rays from the same point, with directions one thousandth of a radian apart. They stay side by side: the gap grows only in proportion to the distance travelled. On a logarithmic scale that curve flattens. The rate of exponential separation, the Lyapunov exponent, is zero. The orbit never repeats, and yet it is perfectly orderly.


### Sinai's disc  [03:58]

Now put the disc back. In nineteen seventy, Sinai proved that obstacles which bulge into the table make the motion chaotic. A flat wall sends parallel rays back as parallel rays. The disc is a curved mirror, like the back of a spoon: parallel rays leave it as a fan.

As a formula: take two neighbouring rays, a small distance q and a small angle alpha apart. A free flight of length tau adds tau times alpha to the distance. A flat wall only changes the signs. A collision with the disc adds to the angle: twice q, divided by the radius times the cosine of the angle of incidence. Once distance and angle have the same sign they keep it, and every visit to the disc makes both larger.

Again two rays, one thousandth of a radian apart, now in the table with the disc. For a short while they travel as one line. Then, after a few visits to the disc, they part, and soon they are in different places of the table. On the logarithmic scale the distance climbs roughly along a straight line: exponential growth. Other pairs, the thin curves, are a little faster or slower; the dashed line is the average rate of the paper.


### The Lyapunov exponent  [05:10]

This rate is the Lyapunov exponent. The paper measures it for discs of many sizes. Per unit of length it rises with the radius, because collisions become more frequent: one point zero six for a radius of zero point four, and two point four for zero point seven six. Per collision it is different: largest near zero point four, with zero point eight two, and only zero point five five at zero point seven six.

So the large disc was not chosen for the largest exponent; the next part gives the reason. For every radius above zero the exponent is positive for almost every orbit. An orbit cannot stay away from the disc: it would be an orbit of the empty hexagon, and almost all of those are dense.

By the formula of Pesin, the exponent is also the entropy of the billiard. Divided by the natural logarithm of two, it is the number of bits per unit of length that the orbit can at most reveal about its start. For our table that is zero point seven nine bits per collision; for the table of the poster, one point one eight. Read the other way round: to follow the orbit, an observer needs that many new bits at every collision. It is a rate, not yet a secret. Part four returns to this.


### Is it ergodic?  [06:26]

One question is open: is the hexagon with the disc really ergodic? The theorem of Sinai covers tables in which every wall curves inwards. Ours has six flat sides, and for such tables ergodicity is not known in general. The paper states it as a conjecture, for discs larger than three quarters of the side that do not touch the walls, with a supporting argument built on a local theorem of Chernov and Simanyi and on the theorem of the next part. One step of it is open.

The simulations are consistent with the conjecture, but a simulation is not a proof. And ergodicity only says that time averages equal averages over the square, not how fast. The device key does not depend on any of this.


### What to remember  [07:12]

The billiard has one rule; in Birkhoff coordinates it keeps area, so an ergodic orbit gives uniform numbers. Without the disc, almost every orbit never repeats, yet neighbours separate only linearly: aperiodic is not random. The disc makes them separate exponentially: in our table at zero point five five per collision, or zero point seven nine bits. And ergodicity of this table is a conjecture with an argument, not a theorem. How large the disc must be is the question of the next part.


## Part 3: The three-quarter theorem (starts at 00:15:41)


### The three-quarter theorem  [00:00]

Part two put a disc into the hexagon. But does every ray meet it? This part proves the one theorem of the film: yes, exactly when the radius exceeds three quarters of the side. Then it shows what a large disc costs, and why the chip has six feeds.


### Orbits that miss the disc  [00:16]

In the table of the 2018 poster, the disc has a radius of zero point four of the side. A typical orbit hits the disc again and again, and each hit spreads the rays.

But the same table holds orbits of another kind. This one runs around the disc and never touches it.

Such a free orbit moves as in the empty hexagon of part two: no chaos. Free orbits are rare. They have measure zero.

But a ray that starts close to one stays close for a long time, and only then finds the disc. That slows the mixing down.


### How large must the disc be?  [00:50]

How large must the disc be, so that no free orbit is left? Let it grow. The triangles are swallowed first, then orbits bouncing between opposite sides, then one hexagon after another.

At zero point seven four, a single family is left: the hexagon through the midpoints of the six sides.

The theorem says where this ends. A free orbit exists if and only if the radius is at most three quarters of the side. At exactly three quarters, the only one is the midpoint hexagon, which touches the disc.


### Proof, first half: the midpoint hexagon is free  [01:24]

The proof has two halves. First, the midpoint hexagon. Take the side as one. A side's midpoint is at root three over two from the centre: the inradius, rho. Two neighbouring midpoints and the centre form an equilateral triangle with side rho.

The chord between them is a side of that triangle, so its distance from the centre is the triangle's height: root three over two times rho. Three quarters.

All six chords pass at three quarters. A disc of radius zero point seven four leaves the orbit free. At zero point seven five it touches all six chords. At zero point seven six it cuts them.


### Proof, second half: no other orbit is free  [02:04]

Now the converse. Let the radius be at least three quarters, and suppose some orbit is still free. Look at one of its wall collisions. Measure its offset from the midpoint of the side: at most one half. And call theta the angle between ray and normal.

The ray arrives along one chord and leaves along another. How far do they pass from the centre? From the midpoint, both would pass at rho sine theta. The offset pushes one chord out, by the offset times cosine theta, and pulls the other in by as much.

The orbit is free, so both distances are at least the radius. The correction is at most one half, less than the radius, so both chords pass the centre on the same side. The nearer one decides: rho sine theta, minus the offset times cosine theta, is at least three quarters.

Drop the subtracted term: rho sine theta alone is at least three quarters. Rho is root three over two, so sine theta is at least root three over two. Theta is at least sixty degrees, at every collision.

The chord that leaves one collision arrives at the next, and all chords pass the centre on the same side. So the orbit goes round the centre in one sense.

Now take one chord, and the two sides it joins. If they are neighbours, the chord cuts off a corner of one hundred and twenty degrees. The other two angles of that triangle add up to sixty. Measured from the normals instead of the walls, theta and theta prime add up to one hundred and twenty.

If the chord skips a side, the walls meet at only sixty degrees, and the sum is sixty. For opposite sides it is zero. But each angle is at least sixty, so the sum is at least one hundred and twenty. A free chord cannot skip a side.

So every chord joins neighbouring sides. The two angles add up to one hundred and twenty, and neither is below sixty: both are exactly sixty degrees.

Put sixty degrees into the inequality. Rho sine theta is three quarters, cosine theta is one half: three quarters, minus half the offset, is at least the radius, which is at least three quarters. So the offset is zero, and the radius exactly three quarters.

A free orbit hits every side at its midpoint, at sixty degrees: it is the midpoint hexagon, and it is free only up to three quarters. Above that, every orbit meets the disc again and again. That proves the theorem.


### Square and triangle  [04:32]

And other tables? Take a square. An orbit that bounces between two opposite sides, close to a third, stays almost one inradius from the centre. To block it, the disc would have to reach the wall.

In an equilateral triangle, orbits that run parallel and close to the sides do the same. No disc at the centre meets every orbit.

A search over lattice directions found free orbits out to zero point four nine nine nine of the side in the square, and zero point two eight eight six in the triangle: the inradius, up to the spacing of the starting points. In the hexagon: zero point seven four nine nine, against the exact three quarters. Of the three regular polygons that tile the plane, only the hexagon can be closed.


### Runs between two visits to the disc  [05:17]

What does a free orbit cost? Count the wall collisions between two visits to the disc, over ten million visits. In the poster's table, the share of long runs falls only as a power law, with slope minus two point zero three. The longest run had eight thousand four hundred and thirty-seven wall collisions. At zero point seven six, none was longer than three.


### Memory of the angle  [05:40]

The consequence is memory. Take the sine of the angle at each wall collision, as a positive number. How much does it say about itself later? In the poster's table, after sixty-four wall collisions, a correlation of zero point zero zero three nine is left: twenty times the noise level. With the large disc, it is lost in the noise after about sixteen.


### The price of a large disc  [06:03]

Why not a larger disc still? It has a price. Only a narrow neck is left between the disc and each side. The table falls into six corner pockets, and a ray stays in its corner for a while.

Measured by the position along the wall, the memory of the corner decays over five wall collisions at zero point seven six, twelve at zero point eight, and thirty-eight at zero point eight four.


### The choice of the radius  [06:28]

So the best radius is just above three quarters: large enough that no orbit is free, small enough that the necks stay open.

The design takes zero point seven six. With a side of thirty micrometres, the disc has a radius of twenty-two point eight micrometres. The theorem asks for more than twenty-two point five. The margin is zero point three micrometres, three hundred nanometres. Later parts assume wall errors of a few nanometres.


### Why the cavity has six feeds  [06:57]

One consequence reaches the chip. As part five will show, light lasts there for only about eight wall collisions: too short to forget the corner. Followed as rays, forty-five percent of the light from one feed ends in its own corner, and four percent in the opposite one. Hence six feeds, one at each corner.


### What to remember  [07:17]

Four things to remember. A free orbit exists exactly when the radius is at most three quarters of the side. Square and triangle cannot be closed by a disc. The hexagon can. At zero point seven six, no run exceeds three, and the angle is forgotten after about sixteen wall collisions. But a large disc remembers the corner: so stay just above three quarters, and feed all six corners. Next: the billiard as a generator of random numbers.


## Part 4: Random numbers from a billiard (starts at 00:23:27)


### Random numbers from a billiard  [00:00]

This film began with a promise: non-repeating pseudo-random numbers from a billiard. This part asks how much of that promise holds. The ideal orbit never repeats. A computed orbit always does. And the raw output can be predicted.


### Bits from wall positions  [00:15]

The generator of the poster is simple. Let the particle bounce, and at each hit on the wall, write down where it landed: the position along the wall, as a fraction of the perimeter, between zero and one.

To get bits, write that fraction in binary. The first bit says which half of the perimeter the ray hit. The second, which quarter. The third, which eighth. So the leading bits say roughly where the ray is: on which side, near which corner. The later bits measure fine detail, far below the length of a side.

Now look at many hits in a row, one line of bits for each. With the large disc, the ray stays near one corner for a few hits: the memory of the corner fades over about five wall hits. So the leading bits of neighbouring positions are related. They remember. The later bits have been stirred at every visit to the disc. They are mixed.


### The tests of SP 800-22  [01:08]

The standard check for such bits is a battery of fifteen statistical tests, published by NIST as S P eight hundred twenty two. The paper runs all fifteen, on one thousand strings of one million bits each, at a level of one percent. Each entry in the table is the number of strings that passed, over the number required.

First, the eight leading bits of each position, for our disc of zero point seven six. Block frequency: no string passes. Matrix rank: none. Spectral test: none. Of the one hundred and eighty eight results of the battery, one hundred and sixty three fail. Raw positions are not good random bits.

Now throw those eight bits away, and keep bits nine to sixteen. Every row passes. Not one of the hundred and eighty eight results lies below the limit. The same holds for the smaller disc of the poster, zero point four.

The last column is a reference: a standard software generator. It misses two of the hundred and eighty eight. By chance alone, perfect strings would miss zero point six on average. So that is not unusual.

But be careful with what this table says. Passing says little about security. The reference generator passes too, and it is not meant for cryptography. NIST itself has announced that it will revise this publication, and reject its use for judging cryptographic generators. The paper uses the tests for one purpose only: to find faults. And they did find one, in the leading bits.


### Evenly spread is not independent  [02:40]

Are the positions at least spread evenly along the wall? Yes. A chi-square test on one hundred cells accepts a uniform position, and a uniform sine of the angle, with p values of zero point six five and zero point seven two. But evenly spread is not the same as independent. The poster's own test shows the difference: an estimate of pi.

Throw points into a square, and count how many fall inside the circle. Four times that share should be pi. For the two coordinates of a point, take two wall positions, eight hits apart, with all their bits. With ten million points, the paper finds three point zero four seven. That is wrong by one hundred and eighty two standard errors. The ray remembers its corner, so the second coordinate is not independent of the first.

Now drop the eight leading bits of every position, and repeat. Three point one four one six: within a tenth of a standard error. To the eye, the two clouds look the same. The count tells them apart. That is how sensitive the use of such numbers is.


### A computer always repeats  [03:45]

Now to the word non-repeating. For the ideal billiard, with real numbers, it is true. Almost every orbit is aperiodic: it never comes back exactly to a state it has had.

A computer has no real numbers. Give it b bits for the position, and b bits for the angle. Then the billiard has only two to the power two b states. Here b is four: two hundred and fifty six cells. After every hit, the state is rounded to its cell.

Follow one rounded orbit. It hops from cell to cell, and sooner or later it must land on a cell it has already visited. From there it has no choice: the same loop, again and again. Every computed orbit ends in a cycle.

How soon? If rounding acts like a random map, the first repeat comes after about one point two five times two to the power b steps. That is about the square root of the number of states, not the number itself. Measured for our disc: between zero point six four and two point one five times two to the power b, for six to eighteen bits.

Continued to double precision, this law gives about two to the power fifty two steps. That is an extrapolation, and a long time, but not forever. And a long period is not security. A counter has a long period, and everyone knows its next number.


### Two positions give the orbit away  [05:07]

Prediction is the more serious limit. Suppose an observer sees two positions in a row. Two points fix a straight line, and that line is the ray. From here, the observer can compute every later hit.

The only protection is that the observer knows the two positions to limited accuracy. The small error grows at every visit to the disc. So the predicted orbit follows the true one for a number of hits, and then leaves it.

How many hits? Give the observer the two positions to k bits each. With twenty four bits, the next fifteen positions are predicted to one thirty-second of the perimeter, in the median case. With forty eight bits, thirty one. A straight line: zero point seven zero positions for every bit known.

That slope is the Lyapunov exponent in another form: the logarithm of two, divided by the exponent per wall hit, is zero point seven one. So the exponent does not hide the start. It is the rate at which the observer must be handed new bits. Raw billiard output is therefore not cryptographically secure, whatever its period.


### Sensitivity to the start  [06:15]

One thing the billiard does well. Change the start by a single bit, and the output should change completely. The paper flips each of the one hundred and four bits of the start. On average, zero point four nine nine nine of a million output bits change. One half is ideal. But the two outputs can agree for up to thirty four positions at the beginning, and those must be thrown away.


### The honest answer  [06:39]

So: non-repeating pseudo-random numbers from a billiard? The ideal orbit never repeats. That part is true. A computed orbit always repeats. And the raw output can be predicted from two positions.

The billiard is a good mixer, and a poor keeper of secrets. So the paper uses it in another way. The secret goes into the walls of a real cavity, which differ from chip to chip. That is the device key. And the randomness comes from the quantum noise of light at the detectors, not from the orbit.

In the chip there is not even a long orbit to use: light lasts for about eight reflections. How rays become light is the next part.


### What to remember  [07:20]

Leading bits remember the corner. Bits nine to sixteen pass every test, and passing says little about security. With b bits per coordinate, a computed orbit repeats after about one point two five times two to the power b steps. Two positions give the orbit away: zero point seven positions for every bit known. A good mixer, a poor keeper of secrets. So the secret goes into the walls, and the randomness comes from quantum noise.


## Part 5: From rays to light (starts at 00:31:15)


### From rays to light  [00:00]

So far the billiard was a game of rays. But a chip holds light, and light is a wave. What is left of chaos in a wave? And how long does light stay in the cavity?


### A linear wave has no Lyapunov exponent  [00:10]

Recall two rays that start a hair apart. After a few visits to the disc they are in different corners. That is the Lyapunov exponent.

Light obeys Maxwell's equations, and in this cavity they are linear. A small change of the input adds only its own small response to the output. So a linear cavity has no Lyapunov exponent. Chaos belongs to the rays, the limit of short waves.


### Three traces of chaos  [00:38]

Still, chaos leaves three traces in the wave. First, a beam follows its ray only for a while. Every collision stretches it, until it is as wide as the cavity. Second, the resonances repel each other, like the eigenvalues of random matrices. This was shown on a Sinai billiard in nineteen eighty-four. Third, the field at any point is a sum of many waves with random phases: speckle. The chip uses the third.

How long is a while? Take a beam one wavelength wide. Our side is sixty wavelengths long. Every collision stretches the width by the same factor. It fills the cavity after the logarithm of sixty, divided by the Lyapunov exponent per collision: seven and a half collisions. The light must last at least that long.


### The cavity  [01:25]

Now the cavity, in cross-section. The light is held in a film of silicon nitride, half a micrometre thick, between oxide. The walls are vertical mirrors of copper, around the hexagon and around the disc. The copper is taller than the film, by at least zero point three micrometres, because part of the light travels in the oxide.

From above it is the table we know: a side of thirty micrometres, a disc of radius twenty-two point eight. Sixteen openings of one micrometre are cut into the outer wall. Six are feeds, one near each corner. Ten are readings, where light leaves towards the detectors.


### Why the walls are metal  [02:05]

Why copper? The film could simply end, with oxide outside. Light at a flat angle is then reflected completely. But steeper light passes into the oxide. In a chaotic cavity every sine of the angle is equally likely, so an oxide wall would lose seventy-three percent of the light at every hit. A metal reflects at all angles.


### How long the light lives  [02:27]

How long does the light stay? At every collision a little is lost. By Fresnel's formula, copper reflects ninety-six and a half percent on average. The sixteen openings take sixteen micrometres out of a boundary of three hundred and twenty-three: another five percent. So the light lasts for about twelve collisions, or zero point five eight picoseconds.

But Fresnel's formula treats the light as a plane wave. In truth, part of it runs in the oxide. At normal incidence, zero point nine four four of the power returns to the film, not zero point nine five five. Near sixty-six degrees the light couples to a wave bound to the copper, and the reflectance falls to zero point two. On average the walls reflect zero point nine three, not zero point nine six five.

So the light lasts for about eight collisions, not twelve. A beam needs seven and a half to spread. Just enough. The first design, with a film of zero point three micrometres, gave about six: too few. And so the orbit that never repeats does not exist in the chip. One pulse of light gives one speckle pattern, and then it is gone.


### The wave solver and its checks  [03:36]

To see the light itself, the paper solves the wave equation in the plane of the cavity: a simulation in two dimensions. The third dimension and rough walls are left out. The walls are cut where they lie, not as staircases. A solver must be checked. For a triangle with known resonances, the error is at most one point five parts in ten thousand. The lowest resonance of the hexagon agrees to seven digits. A copper wall agrees with Fresnel's formula within zero point zero zero six. Energy is conserved, and exchanged ports agree.


### Light in the cavity  [04:12]

Here is that solver at work. Continuous light of nine hundred and forty nanometres enters at feed one, on the lower wall. The beam fans out, meets the disc, and is thrown into the corner on the left. From there it works its way around the disc, through the narrow necks. After seven and a half side lengths of travel, light has reached every part of the cavity. But not evenly: the corner beside the feed stays the brightest. The fine net of bright and dark is speckle. And this is a simulation in two dimensions, not a measurement.


### Rays against waves  [04:47]

Does the wave follow the rays? The paper sends a short pulse along a ray, and measures how far its centre strays. At nine hundred and forty nanometres the wave has left its ray after one point four six side lengths. A shorter wave holds on a little longer. Now take a bundle of twenty thousand rays with the spread of the beam. The wave stays with the bundle: their distance never exceeds zero point one six of a side. So the ray results hold for light as statements about bundles, not single orbits.


### Resonances that repel  [05:20]

The second trace: resonances that repel. Take six hundred and ninety-nine resonances of the closed cavity, and the gaps between neighbours. With the disc, small gaps are rare: the gaps follow the Wigner law of random matrices. Without the disc the law is rejected. The mean ratio of neighbouring gaps is zero point five zero four for our disc, against zero point five three one for random matrices.


### Speckle: the trace the chip uses  [05:45]

The third trace is the one the chip uses. At a reading, many waves arrive over many paths, each with its own phase. Their sum is a complex Gaussian number: its intensity follows an exponential law. The simulated cavity agrees: over the sixty pairs of feed and reading, the contrast is one point one eight, where the exponential law gives one.


### Pumping  [06:08]

Can gain raise the amplitude and keep angle and phase? For uniform gain below saturation, yes. If v solves the wave equation without gain, then v times the exponential of g t over two solves it with gain. Every phase is kept. Only the amplitude grows. The simulation agrees to a tenth of a percent.

Three limits apply. First, light that has travelled longer is amplified more, so the pattern at a fixed frequency does change. In the simulation the light lasts for up to twenty-four reflections instead of ten, and the pattern keeps a similarity of zero point eight eight. Second, with enough gain the cavity becomes a laser and forgets its input. Third, an amplifier that keeps the phase adds noise.

Where would the gain come from? Silicon nitride has none. The candidate is a thin membrane of a three-five semiconductor, bonded on the film. By an estimate with an assumed gain, a membrane of one hundred and fifty nanometres could just reach the threshold of lasing. But a pumped cavity needs its own design. The chip of this paper is not pumped.


### What to remember  [07:17]

A linear cavity has no Lyapunov exponent. Chaos leaves beams that spread, resonances that repel, and speckle. Copper walls hold the light for about eight reflections: just enough, and far from an orbit that never repeats. The wave solver is two-dimensional and passes its checks. It agrees with bundles of rays. Gain could keep the phases, within limits. But this chip is not pumped.


## Part 6: The photonic chip (starts at 00:38:58)


### The photonic chip  [00:00]

The cavity alone is not a chip. This part follows the light from the laser to the detectors, shows how amplitude and phase are read, and puts four cavities on one chip. Every number here comes from simulation; nothing has been measured.


### The path of the light  [00:15]

Start with the laser. A splitter divides its light into six guides, and each guide passes a phase shifter. The six guides feed the cavity, one at each corner.

Ten other openings in the wall let the light out. Each ends in a mixer called a ninety degree hybrid, with four photodiodes behind it. Part of the laser light never enters the cavity. It runs around the outside as reference light and meets every reading in its hybrid.

The six phases have a name: the challenge. They select one pattern of light in the cavity. One sample of all ten outputs is called a frame.


### A phase shifter  [00:52]

A phase shifter is a heater above the guide, five hundred micrometres long. Heat raises the refractive index a little, so the wave under the heater becomes shorter and leaves with a later phase. Ninety seven milliwatts give half a turn, with a time constant of six microseconds.


### Reading amplitude and phase  [01:11]

A photodiode measures intensity only: how strong the light is, but not its phase. So each output is mixed with the reference light. The hybrid adds the two with four different phase steps, and four diodes measure the sums.

The difference of the first pair is proportional to the amplitude times the cosine of the phase. The difference of the second pair gives the sine. Together they are one point in a plane: its distance from the centre is the amplitude, its angle the phase. When the field changes, the point moves.


### Equiprobable keying  [01:44]

To turn a point into bits, divide the plane. The field of the cavity is a Gaussian variable, as part five showed: phase uniform, intensity exponential.

Cut the angle into eight equal sectors, and draw one ring so that half of the points fall inside. It lies at zero point eight three three of the root mean square amplitude. That makes sixteen cells, and for a Gaussian field all are equally likely: four bits per reading, forty per frame.

This keying serves the entropy mode. The key itself is formed differently, as part seven will show.


### Three ways to use the chip  [02:19]

A passive cavity with a fixed input gives a fixed output. Where the uncertainty enters decides what the chip is. As a device key, it comes from manufacture, and the reading must repeat. As an entropy source, it comes from the shot noise of the reference light, with the challenge off. A generator with a secret seed has no advantage over software, and is not used.

The two modes pull in opposite directions. Take an attacker who knows the cavity and the challenge. How many of the four bits of a reading are left to guess? With no signal, vacuum noise fills all cells evenly: four point zero zero bits. With ten photons per reading, zero point seven six. With a thousand, zero point zero seven.

Strong light makes a reading repeatable, which a key needs. No light makes it random, which an entropy source needs. The cavity does not create the entropy. It spreads it over the readings and binds it to the device.


### Four cavities on one chip  [03:18]

One cavity does not hold enough secret for a key of one hundred and twenty eight bits. So the chip has four. Its layout measures three point five three by three point one nine millimetres, with fifty nine pads.

The laser enters at the bottom left, through a tap that divides it between reference and challenge. A tree of splitters sends a quarter of the challenge light to each group of six phase shifters, the red bars.

Each group feeds one cavity, under the red square of its heater. The readings of the four cavities meet in the centre, where thirty couplers in two stages join them into ten guides.

On the right are the ten hybrids, each with four photodiodes. The reference light arrives here around the outside and crosses no other guide. At the bottom is the ring that locks the laser.

There is no optical switch. All four cavities stay lit and are read one after another; the light of the other three is a constant that drops out. The price is light: a reading gets six hundred and forty photons in two nanoseconds, instead of twelve thousand with one cavity. Longer averaging makes up for it.

Here is one cavity up close: copper walls around hexagon and disc, six feeds, ten readings, and the first crossings.


### The parts in three dimensions  [04:35]

Every part was simulated with the full Maxwell equations in three dimensions. Here are the losses in decibels. Bend, crossing, small splitter and coupler each lose less than a tenth. The large splitters, the opening in the copper wall and the hybrid lose about three tenths.

The guides are zero point three eight micrometres wide. The hybrid is a box eight micrometres wide and one hundred and thirty two long. Its quadratures miss ninety degrees by three point seven degrees: a fixed error, which a small matrix removes.


### Checking the layout  [05:09]

A program draws the layout from the simulated part sizes, and a second one checks the finished file alone. It traces the guides through all crossings and compares them with the netlist: one hundred and eighty nine optical connections. It traces the metal to every diode, heater and pad: one hundred and forty four contacts.

Does the check itself work? Thirteen faults were planted: a gap, two joined guides, a missing crossing, an open wire. It found all thirteen. And during the design it found a real short between heater lines.


### Crosstalk at the crossings  [05:45]

Guides cross one hundred and ninety five times, and one reading passes up to twenty one crossings. At each a little light changes guides. That is linear, but not harmless: the two guides differ in length, so their phases drift apart with temperature.

The first crossing passed minus forty seven decibels into the other guide. In a test on eight simulated chips, nine hundred and thirty one of ten thousand seven hundred and fifty two numbers came out wrong. A wider crossing passes minus sixty two decibels, and the same test gives no wrong number.


### The entropy budget  [06:21]

Now the entropy mode, where the receivers see reference light only. Assume ten milliwatts in the guide. Then one hundred and seventy eight microwatts reach each diode, and shot noise exceeds all other noise by eleven point eight decibels. Give the attacker everything except the shot noise: three point two seven of four bits per symbol remain.

With an assumed frame rate, the optical part could deliver sixteen gigabits per second. Our control chip is far slower: two point six megabits per second.

One effect was not expected. The tap cannot switch the challenge off completely: it weakens it by forty seven decibels. A small constant field remains and pushes every point to one side. So the running mean of each quadrature must be subtracted before the cells are decided.


### The package  [07:11]

Finally, the package. This picture is a proposal: no such chip has been made. Seven by seven millimetres and forty eight pins hold three dies: the photonic chip, the laser and the control chip. A host needs seven signals: four wires of a serial port, interrupt, reset and clock.


### What to remember  [07:30]

Six phases go in and ten complex numbers come out, read against reference light. A key wants strong light, an entropy source none. Four cavities share one laser and ten receivers, and the layout was checked against its netlist. All of this is simulation, and the package is a proposal.


## Part 7: The key (starts at 00:46:49)


### The key  [00:00]

A key must be large, and it must return after every power-up. This part counts the secret bits in the walls of one cavity, and shows how an oven, a laser lock and public helper data bring the same numbers back. All of it is simulation; no chip was measured.


### The matrix H  [00:17]

The secret is a table. Six feeds go in, ten readings come out, and each pair has one complex number: an amplitude and a phase. Draw each as a small arrow. Sixty arrows make the matrix H.

Not all of it counts. The guides outside the cavity turn each row and each column by a phase that drifts. So fifteen phases and the total power are removed: of one hundred and twenty real numbers, one hundred and four remain.

We assume the attacker knows the design and its matrix, shown in grey. Only the difference to the design can be secret.


### Walls that move by nanometres  [00:53]

First the shape. Six corners have twelve coordinates, and the disc has a radius: thirteen numbers. Move them by five nanometres, an assumed error, drawn much enlarged, and the arrows turn. Another chip: other arrows.

In simulation, two such chips still share fifty two percent of their symbols, where chance gives six. With only thirteen numbers behind it, the shape holds at most seventy seven bits.

Roughness is richer. An etched wall is uneven along its whole length, so it has many more degrees of freedom. We assume one nanometre, correlated over fifty nanometres.

Its effect follows from reciprocity: sixteen simulations, one per port, give the response to every small displacement.


### The upper limit  [01:39]

How many bits is that? Take the change of H as signal, and the error of a rereading as noise. Each direction in which chips vary gives half the logarithm of one plus signal over noise.

For one cavity, with one nanometre of roughness and five in shape, both assumed, and the laser within three gigahertz, the sum is one hundred and eighty four bits. With the oven and the lock that follow, two hundred and six.

Mind what kind of number this is: an upper limit for an ideal code, on average. A hash needs min-entropy, which is smaller.


### Temperature  [02:13]

Now the enemy: temperature. This sketch shows the response of the cavity against frequency. The laser is the fixed green line. Cool the chip from twenty five degrees to minus forty, and the resonances move up by two hundred and eighty four gigahertz. Heat it to one hundred and twenty five, and they move down by four hundred and thirty six.

The laser now meets another part of the response, and every arrow changes.

Without a lock, the device key fails at every temperature corner except twenty five degrees.

Even a laser that follows exactly is not enough, because the copper expands. A wall of zero point three micrometres grows by up to zero point eight five nanometres at one hundred and twenty five degrees, with bulk expansion assumed. In the test, none of eight keys survived that.


### Remedy one: an oven  [03:04]

So the cavity gets an oven. A heater sheet of eighty micrometres above it holds the film at one hundred and thirty degrees, just above the highest temperature outside. Whatever the weather, the cavity stays the same.

That costs zero point six watts at minus forty degrees. The film settles within zero point three milliseconds; the chip waits one point five. And an oven can heat, but not cool.


### Remedy two: the laser lock  [03:31]

The laser is held by a ring filter of twenty micrometres radius. Light on resonance leaves at the drop port, the rest passes through. The line is seventeen gigahertz wide.

The lock point lies on the flank, seven point nine gigahertz beside the centre, where both outputs are equal. The signal is their difference over their sum, so the laser power cancels. When the laser drifts, a digital integrator pulls it back.


### Helper data and the grid  [03:58]

Still, no two readings are exactly equal. So the chip projects the difference to the design on the forty two directions in which chips vary most.

Put one of these values on a number line with a grid. At enrolment it is rounded to the nearest grid point. That whole number, here three, is secret. The distance to it, the offset, is public helper data.

After the next power-up the value is read again, with a small error. Subtract the public offset, and it lands close to the same grid point. Rounding removes the error: the same whole number, the same key.

The offset tells where the value sits in its cell, but not in which cell. The step is chosen so that one cavity fails once in a million readings.


### The misfit and the fine step  [04:44]

The offsets have a second use. If laser and cavity disagree, the corrected values no longer lie near grid points. Their mean square distance to the grid, in units of the step squared, is the misfit. With no relation to the grid it is zero point zero eight three.

So the chip steps the laser through twenty one positions around the lock point, computes the misfit at each, and stays where it is smallest.

Here is the test on eight simulated chips. Within three gigahertz, every chip returned all forty two numbers, with a misfit of at most zero point zero one five. At ten gigahertz every chip had wrong numbers. With the helper data of another chip the misfit was at least zero point zero six one.


### The count: 61 becomes 53  [05:30]

Now the count. By the linear model, the grid keeps sixty one bits of min-entropy out of two hundred and six, with one nanometre of roughness and five in shape assumed. A plain grid is a simple code.

The model was checked against sixteen chips simulated with errors of five nanometres. It has two point two times the power of their real change, and where the shape counts they spread only zero point seven eight times as far. Counting the smaller spread leaves fifty three bits: still an estimate.

A key of one hundred and twenty eight bits needs sixty four more before the hash, by a design rule: one hundred and ninety two. One cavity is far below. So the chip has four.


### Four cavities  [06:13]

Are four cavities four times as good? Only if their errors are independent. Roughness is. If the shapes differ too, four cavities hold two hundred and twelve bits, under the same assumptions: just above the line.

But a mask error can give all four the same shape, and then the shape counts once. That leaves ninety one bits: too few. Both counts are simulated, with assumed errors. Which case holds must be measured on real chips.


### Reading one cavity among four  [06:41]

Last: all four cavities shine on the same ten receivers. To read one, the chip sets its six phase shifters in seven ways. In setting p, shifter j gets p times j sevenths of a turn.

The seven readings are added with weights that add up to zero in each column. So all that is constant drops out: the light of the other cavities and the converter offsets.

And because seven is prime, each setting uses the same six phases in another order. So every setting draws the same heater power, and the chip neither warms nor cools while it is read.


### What to remember  [07:17]

The secret is the difference between the matrix of a chip and the design: at most two hundred and six bits in one cavity, for the assumed wall errors. It returns only with an oven around the cavity and the laser held within about three gigahertz. Helper data and a grid bring back the same whole numbers. The simple code keeps about fifty three bits per cavity, so the chip needs four, and their shapes must differ. All of this is simulation.


## Part 8: Control chip, security and what remains (starts at 00:54:34)


### Control chip, security and what remains  [00:00]

The photonic chip cannot make a key by itself: something has to run it. This last part shows the control chip and its software, runs the whole device in simulation, and asks what a review of the design found, and what may be claimed.


### Three layers  [00:15]

The device has three layers. A host runs a program in C. A control chip, written in Verilog, runs the ovens, the laser and the phase shifters. And the photonic chip is a model, whose cavity fields come from the wave solver.

A command travels down as a frame on the serial port. The control chip sets the heaters, light comes back through ten receivers, and only the result of an operation with the key returns to the host.


### The sequencer  [00:43]

The heart of the control chip is a sequencer. This bar is one key: twenty seven point four milliseconds. For each cavity it turns on the oven and waits one and a half milliseconds. It calibrates the six phase shifters. Then it reads the cavity at several positions of the laser: twenty one for the first cavity, and five for each of the others.

At every position it fits the phases, projects the matrix on forty two stored directions, and computes the misfit to the helper data. The best position counts. At the end, all whole numbers are hashed into the key.

Synthesis gives about two hundred and fifty thousand gates.


### Registers and frames  [01:22]

The host sees none of this. It sees twenty seven registers of thirty two bits behind the serial port. A frame is five bytes. The first is the address, and its top bit marks a write. Four bytes of data follow. This frame writes four to the command register: answer a challenge.

A read has one empty byte in between, then four bytes come back. Here the status register says: ready, and a key is present.

To run a command, the host writes its input to the data register, writes the number of the command, waits for the interrupt flag, looks at the error register, and reads the result. It never sees a phase shifter.


### The driver in C  [02:02]

A small library in C wraps the registers. It needs two functions from its user: one that sends a frame and one that waits.

A normal start: open the chip, freeze the settings, make the key again from the helper data, derive a key for one purpose, and erase the device key when it is no longer needed.


### A session at the command line  [02:22]

Every call can also be typed. This is a session with the simulated device. Enrolment: the chip reads its four cavities and returns two hundred and eight bytes of helper data, which are public. Then it answers a challenge.

Then the power is lost, and the surroundings go to eighty five degrees. The same question now gets: no key.

The host freezes the settings and hands the helper data back. The chip makes the key again, and the answer is the same. The key is erased, and another chip tries these helper data. It is refused: the reading does not fit.


### The whole device in simulation  [02:58]

The test program has fifteen steps, and all give the expected result. Enrolment takes twelve and a half milliseconds. After a loss of power the key comes back, at eighty five and at minus forty degrees, in twenty seven point four milliseconds. One changed bit of helper data is refused by the check, and another chip is refused with a misfit of zero point zero eight, far above the limit of zero point zero three.

A key at minus forty degrees costs thirty seven millijoules, most of it for the ovens and the phase shifters. That is fine for a module that starts a few times a day, and too much for harvested power. Keep in mind what was run: two simulated chips at three temperatures. That shows that the parts work together under our assumptions. It gives no failure rate.


### Five rules  [03:47]

Five rules protect the key. One: raw readings, whole numbers and the key have no path to the serial port. Two: a cavity whose matrix is empty is refused. Three: the largest accepted misfit has a fixed limit of zero point zero five. Four: a tamper input erases the key at once. Five: once the settings are frozen, the misfit itself is kept back. Rules two, three and five are there because a review of our own design found two holes.


### The review: a known key  [04:15]

The first finding. In an earlier version, one register alone set the largest accepted misfit.

Somebody could block the light, so that the matrix is empty, supply helper data of zeros, and open the limit. The chip then hashed whole numbers that were all zero, and gave a key that the attacker knows.

Now an empty matrix is refused, and the limit is fixed in the chip. The register can lower it, but not raise it.


### The review: the misfit is an oracle  [04:42]

The second finding is the misfit itself. Helper data come from outside, and the misfit says how well they fit.

So a host can take one offset, move it a little, ask for a key, and read the misfit. Where the misfit is smallest, the offset fits. Number by number, it finds them all. In our model, about six thousand five hundred requests, three minutes, give the offsets of one cavity at all twenty one laser positions.

The offsets at the frequency of enrolment are public anyway. Those at the other frequencies are not, and we have not counted how many secret bits they cost.


### The repair  [05:17]

The repair. Once the settings are frozen by the lock-down, the chip tells less. A reading that does not fit is reported like a failed check: one error for all causes. The misfit is shown only if a key was made. And the run takes the same steps either way.

Before the lock-down the host still sees the misfit, because production needs it, and that host must be trusted. A product must shut this door with a fuse, and no fuse is designed.


### What may be claimed  [05:46]

A device key is judged by three questions. Is it different in every chip? A cavity holds at most two hundred and six secret bits, with assumed errors, and our code keeps about fifty three. Four cavities reach a hundred and twenty eight bits if their shape errors are independent, with little reserve. Does it repeat? In simulation, yes, if the cavity is held at one temperature and the laser within about three gigahertz. Can it be learned? Yes, by whoever sees the raw outputs for six inputs, because the cavity is linear. So this is a device key only, not a circuit that answers public challenges.


### Against keys from electronic circuits  [06:24]

Keys from the variations of transistors are in products, and their figures are measured. They need femtojoules to picojoules for each raw bit. Our simulated chip needs thirty seven millijoules for a hundred and twenty eight bits. Each mark on this scale is a factor of a thousand. A key from ring oscillators takes five point six milliseconds. Ours takes twenty seven point four, with a laser, four ovens and a second chip. As a key alone, the photonic chip loses on every count in the table.

Three things could speak for it, and we have shown none of them. It identifies the photonic chip itself. The secret is not held in cells that have a state. And the same receivers give random bits.


### What is not done  [07:09]

And much is not done. There is no chip and no process. There are no measured statistics of real walls. The whole cavity has not been simulated in three dimensions. The laser with the needed stability, a fuse, masking against electrical side channels, converters and heater drivers, place and route: all open. And the package shown in this film is a proposal.


### What to remember  [07:32]

This closes the film. A ball in a hexagon meets the disc on every path, once the radius is three quarters of the side. The billiard mixes well, but it keeps no secret. So the chip puts the secret into the walls of a cavity: at most two hundred and six bits each, about fifty three kept, four cavities for one key. The key repeats only with an oven and a locked laser, and stays secret only if raw readings never leave the chip. All of this is design and simulation. The next steps are measurements on real walls, of their roughness and shape, that no simulation replaces.
