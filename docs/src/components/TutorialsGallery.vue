<script setup lang="ts">
// The tutorials as cards, by section: a thumbnail of the result, the title, the story,
// what the tutorial teaches, and its facts. Data in tutorials.ts. A thumbnail is saved by
// its page at build time; when it is missing (a page built in draft mode), the card shows
// no image.
import { reactive } from 'vue'
import { withBase } from 'vitepress'
import { sections } from './tutorials'

const missing = reactive<Record<string, boolean>>({})
</script>

<template>
  <div v-for="section in sections" :key="section.title" class="tuto-section">
    <h3 class="tuto-section-title">{{ section.title }}</h3>
    <p class="tuto-section-blurb">{{ section.blurb }}</p>
    <div class="tuto-gallery">
      <a
        v-for="tu in section.tutorials"
        :key="tu.id"
        class="tuto-card"
        :href="withBase(`/tutorial-${tu.id}`)"
      >
        <div v-if="!missing[tu.id]" class="tuto-card-thumb">
          <img
            :src="withBase(`/gallery/${tu.id}.svg`)"
            :alt="`A figure of the tutorial ${tu.title}`"
            loading="lazy"
            @error="missing[tu.id] = true"
          />
        </div>
        <div class="tuto-card-body">
          <div class="tuto-card-title">{{ tu.title }}</div>
          <p class="tuto-card-story">{{ tu.story }}</p>
          <p class="tuto-card-learn"><strong>You will see:</strong> {{ tu.learn }}</p>
          <div class="tuto-facts">
            <span v-for="fact in tu.facts" :key="fact" class="tuto-fact">{{ fact }}</span>
          </div>
        </div>
      </a>
    </div>
  </div>
</template>
