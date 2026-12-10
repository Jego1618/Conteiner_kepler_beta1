FROM docker.io/library/debian:forky

RUN apt-get update && apt-get install -y --no-install-recommends \
        g++ \
        libsfml-dev \
        libgl1-mesa-dev \
        libx11-dev \
        libxrandr-dev \
        libxcursor-dev \
        libxi-dev \
        libudev-dev \
        libfreetype-dev \
        #visualizer
        xvfb \
        x11vnc \
        novnc \
        fluxbox \
    && rm -rf /var/lib/apt/lists/*

# Copy the source code and compile it
COPY main_kepler.cpp visualizer.cpp energy_momentum.h collider.h integrator.h particle.h kone.h visualizer.h kthree.h ktwo.h .

RUN g++ -std=c++23 -g main_kepler.cpp visualizer.cpp \
    -lsfml-graphics -lsfml-window -lsfml-system -lGL -lX11 \
    -o /usr/local/bin/test.x

WORKDIR /data

# Default command
CMD ["test.x"]

#windows: docker build -t test .

#1
#run: docker run --rm test > "datos.txt"
#bash: docker run --rm -it -v "${PWD}:/data" test bash

#2
#docker run -d --name sfml-vnc -p 6080:6080 -v "$(pwd):/data" test sleep infinity
#docker exec -it sfml-vnc bash
#Xvfb :99 -screen 0 1280x800x24 & fluxbox -display :99 & x11vnc -display :99 -nopw -forever -shared -bg websockify --web=/usr/share/novnc/ 6080 localhost:5900 &

#grep -rnE "Xvfb|fluxbox|x11vnc|websockify|python" /proc/[0-9]*/cmdline 2>/dev/null | tr '\0' ' '

#Xvfb :99 -screen 0 1280x800x24 >/tmp/xvfb.log 2>&1 &
sleep 1
fluxbox -display :99 >/tmp/fluxbox.log 2>&1 &
x11vnc -display :99 -rfbport 5900 -nopw -forever -shared -bg -o /tmp/x11vnc.log
sleep 1
NOVNC_WEB=$(dirname "$(find /usr -name "vnc.html" 2>/dev/null | head -n 1)")
websockify --web="$NOVNC_WEB" 0.0.0.0:6080 localhost:5900 >/tmp/websockify.log 2>&1 &
#

#/vnc.html
#run: DISPLAY=:99 test.x
