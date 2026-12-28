#include "parallel.h"

// Основной поток тоже работает, у него номер 0.
Team::Team(int p) : workers(p - 1) {
    for (auto& w : workers) {
        w.team = this;
        w.id = created + 1;
        if (pthread_create(&w.thread, nullptr, worker, &w) != 0) break;
        ++created;
    }
}

bool Team::ready() const {
    return created == int(workers.size());
}

Team::~Team() {
    pthread_mutex_lock(&mutex);
    stop = true;
    pthread_cond_broadcast(&start);
    pthread_mutex_unlock(&mutex);
    for (int i = 0; i < created; ++i) pthread_join(workers[i].thread, nullptr);
    pthread_cond_destroy(&start);
    pthread_cond_destroy(&done);
    pthread_mutex_destroy(&mutex);
}

void Team::part(int id) {
    long long length = end - first;
    int p = created + 1;
    int left = first + length * id / p;
    int right = first + length * (id + 1) / p;
    if (left < right) work(*task, left, right);
}

void* Team::worker(void* arg) {
    Worker& w = *static_cast<Worker*>(arg);
    Team& t = *w.team;
    int last = 0;
    pthread_mutex_lock(&t.mutex);
    for (;;) {
        while (!t.stop && last == t.generation)
            pthread_cond_wait(&t.start, &t.mutex);
        if (t.stop) break;

        last = t.generation;
        pthread_mutex_unlock(&t.mutex);
        t.part(w.id);
        pthread_mutex_lock(&t.mutex);
        if (++t.finished == t.created) pthread_cond_signal(&t.done);
    }
    pthread_mutex_unlock(&t.mutex);
    return nullptr;
}

void Team::run(Work job, const Task& data, int begin, int limit) {
    if (created == 0) {
        job(data, begin, limit);
        return;
    }
    pthread_mutex_lock(&mutex);
    work = job;
    task = &data;
    first = begin;
    end = limit;
    finished = 0;
    ++generation;
    pthread_cond_broadcast(&start);
    pthread_mutex_unlock(&mutex);

    part(0);

    pthread_mutex_lock(&mutex);
    while (finished < created) pthread_cond_wait(&done, &mutex);
    pthread_mutex_unlock(&mutex);
}
